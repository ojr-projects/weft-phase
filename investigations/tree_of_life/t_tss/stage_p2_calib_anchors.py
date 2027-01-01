"""Stage 1A blinded calibration anchor staging for EXP T-TSS (P2).

Stages DEV-only promoters, TSS Frame-RepSplit diagnostics, and physical dyad /
PE-MNase / naked-DNA histograms for S. cerevisiae (scer_R64), S. pombe (spom),
and A. thaliana (atha_TAIR10). Blinded Stage-1A ONLY; zero AST assert statements.
"""
from __future__ import annotations

import argparse, bisect, gzip, json, math, os, shutil, struct, subprocess, sys, threading, time, zlib
from collections import defaultdict
from pathlib import Path
from typing import Any, Mapping, Sequence

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.ceiling_and_gates import PERIOD_ROT_BP, evaluate_stage1a_ceiling
from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.map_adapter import (
    PromoterAnchor, _accumulate_mid2x_into_hist, extract_bigwig_dyad_profiles,
)
from investigations.tree_of_life.t_tss.starts_adapter import (
    GeneModel, TSSCall, cds_intervals_to_relative_half_open, evaluate_frame_repsplit,
    extract_promoter_sequence, parse_cigar_stats, parse_gff_protein_coding_genes,
    parse_sam_optional_tags, read_fasta_dev,
)

EXT_ROOT = Path("/home/oliver/data/weft_phase_ext")
STAGE_ROOT = EXT_ROOT / "t_tss_stage1"
STAGED_DIR, SCRATCH_DIR, BT2_ROOT = STAGE_ROOT / "staged/calib", STAGE_ROOT / "scratch_calib", STAGE_ROOT / "bt2_idx"
OUT_JSON = REPO_ROOT / "results/t_tss/stage1a_ceiling_calib_anchors.json"
BT2_BIN, BT2_BUILD = "/home/oliver/mamba/envs/depth/bin/bowtie2", "/home/oliver/mamba/envs/depth/bin/bowtie2-build"
SCER_BW_DIR = EXT_ROOT / "tol_calibration_refs/yeast_h3q85c_gse97290"
SPOM_EXP1 = EXT_ROOT / "tol_calibration_refs/spombe_h4s47c_gse46975/GSM1142337_Spombe_Exp1_alignment.txt.gz"
REFS = {
    "scer_R64": (EXT_ROOT / "tol_calibration_refs/saccharomyces/scer_R64.genomic.fna.gz", EXT_ROOT / "tol_calibration_refs/saccharomyces/scer_R64.genomic.gff.gz"),
    "spom": (EXT_ROOT / "tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz", EXT_ROOT / "tol_stage0/pombe_hermes/GCF_000002945.1_ASM294v2_genomic.gff.gz"),
    "atha_TAIR10": (STAGE_ROOT / "refs/atha_TAIR10/GCF_000001735.4_TAIR10.1_genomic.fna.gz", STAGE_ROOT / "refs/atha_TAIR10/GCF_000001735.4_TAIR10.1_genomic.gff.gz"),
}
SCER_CMAP = {k: v for p, v in [(("chrI", "I"), "NC_001133.9"), (("chrIII", "III"), "NC_001135.5"), (("chrV", "V"), "NC_001137.3"), (("chrVII", "VII"), "NC_001139.9"), (("chrIX", "IX"), "NC_001141.2"), (("chrXI", "XI"), "NC_001143.9"), (("chrXIII", "XIII"), "NC_001145.3"), (("chrXV", "XV"), "NC_001147.6")] for k in p}
SPOM_CMAP = {k: v for p, v in [(("chrI", "I", "chr1", "1"), "NC_003424.3"), (("chrII", "II", "chr2", "2"), "NC_003423.3"), (("chrIII", "III", "chr3", "3"), "NC_003421.2")] for k in p}
ATHA_CMAP = {k: v for p, v in [(("1", "chr1", "Chr1"), "NC_003070.9"), (("2", "chr2", "Chr2"), "NC_003071.7"), (("3", "chr3", "Chr3"), "NC_003074.8"), (("4", "chr4", "Chr4"), "NC_003075.7"), (("5", "chr5", "Chr5"), "NC_003076.8")] for k in p}
_ENA, _GEO, _YTSS = "http://ftp.sra.ebi.ac.uk/vol1/fastq", "https://ftp.ncbi.nlm.nih.gov/geo/samples", "http://www.yeastss.org/jbrowse/JBrowse_data"
URLS = {
    "ScerYPD.1.ctss": f"{_YTSS}/Saccharomyces_cerevisiae/ctss/ScerYPD.1.ctss", "ScerYPD.2.ctss": f"{_YTSS}/Saccharomyces_cerevisiae/ctss/ScerYPD.2.ctss",
    "Spom1.ctss": f"{_YTSS}/Schizosaccharomyces_pombe/Spom1.ctss", "Spom2.ctss": f"{_YTSS}/Schizosaccharomyces_pombe/Spom2.ctss",
    "GSM1142338_Spombe_Exp2_alignment.txt.gz": f"{_GEO}/GSM1142nnn/GSM1142338/suppl/GSM1142338_Spombe_Exp2_alignment.txt.gz",
    "GSM7439213_atha_leaf_csRNA_r1.bed.gz": f"{_GEO}/GSM7439nnn/GSM7439213/suppl/GSM7439213_A.thaliana-leaf_csRNA-seq_r1.bed.gz",
    "GSM7439214_atha_leaf_csRNA_r2.bed.gz": f"{_GEO}/GSM7439nnn/GSM7439214/suppl/GSM7439214_A.thaliana-leaf_csRNA-seq_r2.bed.gz",
    "SRR5681110.fastq.gz": f"{_ENA}/SRR568/000/SRR5681110/SRR5681110.fastq.gz", "SRR5681112.fastq.gz": f"{_ENA}/SRR568/002/SRR5681112/SRR5681112.fastq.gz",
    **{f"{r}_{m}.fastq.gz": f"{_ENA}/SRR172/00{r[-1]}/{r}/{r}_{m}.fastq.gz" for r in ("SRR1727533", "SRR1727534", "SRR1727535", "SRR1727536", "SRR1727541", "SRR1727542") for m in (1, 2)},
}


class PureBigWigReader:
    """Pure-Python UCSC BigWig reader with chrom remapping & exact integer count recovery."""

    def __init__(self, path: str | Path, *, chrom_map: Mapping[str, str] | None = None, recover_int: bool = False) -> None:
        self._fh = check_path_allowed(path).open("rb")
        magic, _v, _z, c_off, _do, i_off, _, _, _, _, u_sz, _ = struct.unpack("<IHHQQQHHQQIQ", self._fh.read(64))
        if magic != 0x888FFC26:
            self._fh.close()
            raise ValueError(f"Unsupported BigWig magic {hex(magic)}")
        self._u_sz, self._rec_int, self.quantum = int(u_sz), bool(recover_int), None
        self._raw_chroms, self._raw_to_id, self._blocks, self._cache = {}, {}, defaultdict(list), {}
        self._fh.seek(c_off)
        self._key_sz = int(struct.unpack("<IIIIQQ", self._fh.read(32))[2])
        self._walk_bpt(self._fh.tell())
        self._fh.seek(i_off + 48)
        self._walk_rt(self._fh.tell())
        cmap = dict(chrom_map) if chrom_map else {}
        self._m2r = {cmap.get(rc, rc): rc for rc in self._raw_chroms}

    def _walk_bpt(self, off: int) -> None:
        self._fh.seek(off)
        leaf, _, cnt = struct.unpack("<BBH", self._fh.read(4))
        if leaf:
            for _ in range(cnt):
                k = self._fh.read(self._key_sz).split(b"\x00", 1)[0].decode("ascii")
                cid, csz = struct.unpack("<II", self._fh.read(8))
                self._raw_chroms[k], self._raw_to_id[k] = int(csz), int(cid)
        else:
            for co in [struct.unpack("<Q", (self._fh.read(self._key_sz), self._fh.read(8))[1])[0] for _ in range(cnt)]:
                self._walk_bpt(co)

    def _walk_rt(self, off: int) -> None:
        self._fh.seek(off)
        leaf, _, cnt = struct.unpack("<BBH", self._fh.read(4))
        if leaf:
            for _ in range(cnt):
                sc, _sb, ec, _eb, doff, dsz = struct.unpack("<IIIIQQ", self._fh.read(32))
                for cid in range(sc, ec + 1):
                    self._blocks[int(cid)].append((int(doff), int(dsz)))
        else:
            for co in [struct.unpack("<IIIIQ", self._fh.read(24))[4] for _ in range(cnt)]:
                self._walk_rt(co)

    def chroms(self) -> dict[str, int]:
        return {mc: self._raw_chroms[rc] for mc, rc in self._m2r.items()}

    def _load(self, rc: str) -> np.ndarray:
        if rc in self._cache:
            return self._cache[rc]
        cid, arr = self._raw_to_id[rc], np.zeros(self._raw_chroms[rc], dtype=np.float64)
        for doff, dsz in self._blocks.get(cid, ()):
            self._fh.seek(doff)
            raw = zlib.decompress(self._fh.read(dsz)) if self._u_sz > 0 else self._fh.read(dsz)
            b_cid, b_s, _be, step, span, btype, _, cnt = struct.unpack("<IIIIIBBH", raw[:24])
            if b_cid != cid:
                continue
            pos = 24
            if btype == 1:
                for _ in range(cnt):
                    s0, e0, val = struct.unpack("<IIf", raw[pos : pos + 12])
                    arr[s0:e0], pos = val, pos + 12
            elif btype == 2:
                for _ in range(cnt):
                    s0, val = struct.unpack("<If", raw[pos : pos + 8])
                    arr[s0 : s0 + span], pos = val, pos + 8
            elif btype == 3:
                vals = np.frombuffer(raw[pos : pos + 4 * cnt], dtype="<f4")
                if step == 1 and span == 1:
                    arr[b_s : b_s + cnt] = vals
                else:
                    for j, v in enumerate(vals):
                        arr[b_s + j * step : b_s + j * step + span] = v
        if self._rec_int and np.any(arr > 0.0):
            self.quantum = float(np.min(arr[arr > 0.0]))
            arr = np.rint(arr / self.quantum)
        self._cache[rc] = arr
        return arr

    def values(self, chrom: str, start: int, end: int, numpy: bool = True) -> np.ndarray:
        a = self._load(self._m2r[chrom])[start:end]
        return a if numpy else a.tolist()

    def close(self) -> None:
        self._fh.close()
        self._cache.clear()


def download_file(url: str, dest: Path, max_attempts: int = 8) -> Path:
    check_path_allowed(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    for attempt in range(1, max_attempts + 1):
        rc = subprocess.run(["curl", "-fSL", "-C", "-", "--connect-timeout", "30", "--speed-time", "45", "--speed-limit", "8000", "-o", str(tmp), url], check=False).returncode
        if rc == 0 and tmp.is_file() and tmp.stat().st_size > 0:
            tmp.replace(dest)
            return dest
        if attempt == max_attempts:
            raise RuntimeError(f"Download failed after {max_attempts} attempts (rc={rc}): {url}")
        time.sleep(min(15, 2 * attempt))
    return dest


def ensure_bt2_index(fasta_gz: Path, prefix: Path, threads: int = 6) -> Path:
    check_path_allowed(fasta_gz)
    check_path_allowed(prefix)
    if not (prefix.parent / f"{prefix.name}.1.bt2").is_file():
        prefix.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([BT2_BUILD, "--quiet", "--threads", str(threads), str(fasta_gz), str(prefix)], check=True)
    return prefix


def parse_mapped_ctss(path: Path, *, sp: str, sg: SplitGuard, cmap: Mapping[str, str], fmt: str) -> dict[tuple[str, str], dict[int, float]]:
    safe, counts = check_path_allowed(path), defaultdict(lambda: defaultdict(float))
    with (gzip.open if safe.suffix == ".gz" else open)(safe, "rt", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            ps = line.split("\t")
            raw_c = ps[0].strip('"')
            if not sg.is_dev_chrom(sp, raw_c):
                continue
            chrom = cmap.get(raw_c, raw_c)
            if not sg.is_dev_chrom(sp, chrom):
                continue
            if fmt == "yeastss" and len(ps) >= 4:
                pos0, strand, w = int(ps[1]) - 1, ps[2].strip('"'), float(ps[3])
            elif fmt == "bed6" and len(ps) >= 6:
                strand = ps[5].strip('"')
                pos0, w = (int(ps[1]) if strand == "+" else int(ps[2]) - 1), (float(ps[4]) if ps[4] not in (".", "") else 1.0)
            else:
                continue
            if strand in ("+", "-") and pos0 >= 0 and w > 0.0 and not sg.is_excluded_locus(sp, chrom, pos0):
                counts[(chrom, strand)][pos0] += w
    return {k: dict(v) for k, v in counts.items()}


def fast_call_tss_clusters(
    ctss: Mapping[tuple[str, str], Mapping[int, float]], *, genes: Sequence[GeneModel], fasta_seqs: Mapping[str, str],
    half_win: int = 550, cluster_w: int = 50, min_tags: float = 5.0, max_utr5: int = 1000, max_cds: int = 50,
) -> list[TSSCall]:
    by_cs: dict[tuple[str, str], list[GeneModel]] = defaultdict(list)
    for g in genes:
        by_cs[(g.chrom, g.strand)].append(g)
    atgs = {k: sorted(((g.first_cds_base0, g) for g in v), key=lambda t: (t[0], t[1].gene_id)) for k, v in by_cs.items()}
    atg_c, best_by_gene = {k: [t[0] for t in v] for k, v in atgs.items()}, {}
    for (chrom, strand), pmap in sorted(ctss.items()):
        if not pmap or (chrom, strand) not in atgs or chrom not in fasta_seqs:
            continue
        s_pos, claimed, g_list, g_atgs, seq_chr = sorted(pmap.keys()), set(), atgs[(chrom, strand)], atg_c[(chrom, strand)], fasta_seqs[chrom]
        for t_dom in sorted(s_pos, key=lambda p: (-pmap[p], p if strand == "+" else -p)):
            if t_dom in claimed:
                continue
            members = [(p, float(pmap[p])) for p in s_pos[bisect.bisect_left(s_pos, t_dom - cluster_w) : bisect.bisect_right(s_pos, t_dom + cluster_w)] if p not in claimed]
            claimed.update(p for p, _ in members)
            tot_w = sum(w for _, w in members)
            if tot_w < min_tags:
                continue
            a_lo = bisect.bisect_left(g_atgs, (t_dom - max_cds) if strand == "+" else (t_dom - max_utr5))
            a_hi = bisect.bisect_right(g_atgs, (t_dom + max_utr5) if strand == "+" else (t_dom + max_cds))
            best_g, best_utr = None, None
            for atg0, g in g_list[a_lo:a_hi]:
                utr5 = (atg0 - t_dom) if strand == "+" else (t_dom - atg0)
                if -max_cds <= utr5 <= max_utr5 and (best_utr is None or abs(utr5) < abs(best_utr)):
                    best_g, best_utr = g, utr5
            if best_g is None or best_utr is None:
                continue
            pseq = extract_promoter_sequence(seq_chr, t_dom, strand, half_win=half_win)
            if pseq is None:
                continue
            coords, ws = np.array([p for p, _ in members], dtype=np.float64), np.array([w for _, w in members], dtype=np.float64)
            da = coords if strand == "+" else -coords
            od = np.argsort(da)
            cdf = np.cumsum(ws[od]) / tot_w
            q25, q75 = float(da[od[min(int(np.searchsorted(cdf, 0.25)), len(da) - 1)]]), float(da[od[min(int(np.searchsorted(cdf, 0.75)), len(da) - 1)]])
            call = TSSCall(best_g.gene_id, chrom, strand, t_dom, float(np.sum(coords * ws) / tot_w), tot_w, float(pmap[t_dom]), max(0.0, q75 - q25), int(best_utr), cds_intervals_to_relative_half_open(best_g.cds_intervals_0, t_dom, strand), pseq, True)
            if best_g.gene_id not in best_by_gene or call.total_tags > best_by_gene[best_g.gene_id].total_tags:
                best_by_gene[best_g.gene_id] = call
    return sorted(best_by_gene.values(), key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id))


def collapse_nonoverlapping(calls: Sequence[TSSCall], min_sep_bp: int = 1000) -> list[TSSCall]:
    kept_pos, kept = defaultdict(list), []
    for c in sorted(calls, key=lambda x: (-x.total_tags, x.chrom, x.tss_pos0, x.strand, x.gene_id)):
        if c.promoter_seq is None or "N" in c.promoter_seq:
            continue
        ps = kept_pos[c.chrom]
        idx = bisect.bisect_left(ps, c.tss_pos0)
        if (idx > 0 and abs(c.tss_pos0 - ps[idx - 1]) < min_sep_bp) or (idx < len(ps) and abs(ps[idx] - c.tss_pos0) < min_sep_bp):
            continue
        ps.insert(idx, c.tss_pos0)
        kept.append(c)
    return sorted(kept, key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id))


def _pack_csr(rows: Sequence[Sequence[tuple[float, float]]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    s, e, p = [], [], [0]
    for r in rows:
        s.extend(float(lo) for lo, _ in r)
        e.extend(float(hi) for _, hi in r)
        p.append(len(s))
    return np.asarray(s, dtype=np.float64), np.asarray(e, dtype=np.float64), np.asarray(p, dtype=np.int32)


def _merge_holes(cds_rel: Sequence[tuple[float, float]]) -> list[tuple[float, float]]:
    ivs = sorted([(-35.0, 11.0)] + [(float(a), float(b)) for a, b in cds_rel if b > a])
    out = [ivs[0]]
    for lo, hi in ivs[1:]:
        out[-1] = (out[-1][0], max(out[-1][1], hi)) if lo <= out[-1][1] else out[-1]
        if lo > out[-1][1]:
            out.append((lo, hi))
    return out


def load_anchor_promoters(sp: str, sg: SplitGuard, r1_k: str, r2_k: str, cmap: Mapping[str, str], fmt: str, threads: int) -> tuple[Any, ...]:
    fa_p, gff_p = REFS[sp]
    bt2 = ensure_bt2_index(fa_p, BT2_ROOT / sp / sp, threads=threads)
    fa, genes = read_fasta_dev(fa_p, species_key=sp, split_guard=sg), parse_gff_protein_coding_genes(gff_p, species_key=sp, split_guard=sg)
    c1 = parse_mapped_ctss(download_file(URLS[r1_k], SCRATCH_DIR / r1_k), sp=sp, sg=sg, cmap=cmap, fmt=fmt)
    c2 = parse_mapped_ctss(download_file(URLS[r2_k], SCRATCH_DIR / r2_k), sp=sp, sg=sg, cmap=cmap, fmt=fmt)
    raw = fast_call_tss_clusters(c1, genes=genes, fasta_seqs=fa)
    calls = collapse_nonoverlapping(raw, min_sep_bp=1000)
    return bt2, fa, genes, raw, calls, c2, evaluate_frame_repsplit(calls, c2)


def build_base_npz(sp: str, calls: Sequence[TSSCall], rep2: Mapping[tuple[str, str], Mapping[int, float]], rs: Mapping[str, Any], offsets: np.ndarray) -> dict[str, Any]:
    r2_p, r2_s = np.full(len(calls), -1, dtype=np.int64), np.full(len(calls), np.nan, dtype=np.float64)
    for i, c in enumerate(calls):
        pm = rep2.get((c.chrom, c.strand))
        loc = [(int(p), float(w)) for p, w in pm.items() if abs(int(p) - c.tss_pos0) <= 50 and float(w) > 0.0] if pm else []
        if sum(w for _, w in loc) >= 3.0:
            t2 = max(loc, key=lambda pw: (pw[1], -pw[0] if c.strand == "+" else pw[0]))[0]
            r2_p[i], r2_s[i] = t2, (float(t2 - c.tss_pos0) if c.strand == "+" else float(c.tss_pos0 - t2))
    cs, ce, cp = _pack_csr([c.cds_intervals_rel_bp for c in calls])
    hs, he, hp = _pack_csr([_merge_holes(c.cds_intervals_rel_bp) for c in calls])
    return {
        "species_key": np.asarray(sp), "exposure_role": np.asarray("WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY"),
        "offsets_bp": offsets.astype(np.int32), "seq_half_win": np.asarray(550, dtype=np.int32), "core_mask_half_open": np.asarray([-35.0, 11.0], dtype=np.float64),
        "gene_id": np.asarray([c.gene_id for c in calls]), "chrom": np.asarray([c.chrom for c in calls]), "strand": np.asarray([c.strand for c in calls]),
        "tss_pos0": np.asarray([c.tss_pos0 for c in calls], dtype=np.int64), "tss_pos0_rep2": r2_p, "tss_rep_shift_bp": r2_s,
        "tss_weighted_mean_pos0": np.asarray([c.weighted_mean_pos0 for c in calls], dtype=np.float64), "tss_total_tags": np.asarray([c.total_tags for c in calls], dtype=np.float64),
        "tss_dominant_tags": np.asarray([c.dominant_tags for c in calls], dtype=np.float64), "tss_iqr_bp": np.asarray([c.iqr_bp for c in calls], dtype=np.float64),
        "utr5_len_bp": np.asarray([c.utr5_len_bp for c in calls], dtype=np.int32), "block_id_100kb": np.asarray([f"{c.chrom}:{c.tss_pos0 // 100000}" for c in calls]),
        "promoter_seq": np.asarray([c.promoter_seq or "" for c in calls]), "cds_rel_starts": cs, "cds_rel_ends": ce, "cds_row_ptr": cp,
        "holes_rel_starts": hs, "holes_rel_ends": he, "holes_row_ptr": hp, "repsplit_shifts_bp": np.asarray(rs["shifts_bp"], dtype=np.float64),
    }


def stream_tlseq_5prime(fq_gz: Path, *, bt2_prefix: Path, sp: str, sg: SplitGuard, threads: int = 6, linker: str = "AGGCACCTGAAA") -> tuple[dict[tuple[str, str], dict[int, float]], dict[str, int]]:
    check_path_allowed(fq_gz)
    counts, stats = defaultdict(lambda: defaultdict(float)), {"n_raw_reads": 0, "n_linker_trimmed": 0, "n_dev_mapq30": 0}
    bt2 = subprocess.Popen([BT2_BIN, "-p", str(threads), "-x", str(bt2_prefix), "-U", "-"], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if bt2.stdin is None or bt2.stdout is None:
        raise RuntimeError("Failed to open bowtie2 pipes for TL-seq.")

    def _feed() -> None:
        buf: list[str] = []
        with gzip.open(fq_gz, "rt", encoding="ascii", errors="replace") as fh:
            while (h := fh.readline()):
                s, _p, q = fh.readline(), fh.readline(), fh.readline()
                stats["n_raw_reads"] += 1
                idx = s.find(linker)
                if 0 <= idx <= 12:
                    ts, tq = s[idx + len(linker) :].rstrip("\n"), q[idx + len(linker) :].rstrip("\n")
                    if len(ts) >= 24 and len(ts) == len(tq):
                        stats["n_linker_trimmed"] += 1
                        buf.append(f"{h}{ts}\n+\n{tq}\n")
                        if len(buf) >= 4096:
                            bt2.stdin.write("".join(buf))
                            buf.clear()
        if buf:
            bt2.stdin.write("".join(buf))
        bt2.stdin.close()

    t = threading.Thread(target=_feed, daemon=True)
    t.start()
    for line in bt2.stdout:
        if line.startswith("@"):
            continue
        ps = line.rstrip("\n").split("\t")
        if len(ps) < 11 or not sg.is_dev_chrom(sp, ps[2]):
            continue
        flag = int(ps[1])
        av, xv, _ = parse_sam_optional_tags(ps[11:])
        if (flag & 0x904) or int(ps[4]) < 30 or (av is not None and xv is not None and (av - xv) < 10):
            continue
        rl, ls, ts = parse_cigar_stats(ps[5])
        rev = bool(flag & 0x10)
        p5 = (int(ps[3]) - 1) if not rev else (int(ps[3]) - 1 + rl - 1)
        if rl > 0 and not ((not rev and ls > 5) or (rev and ts > 5)) and p5 >= 0 and not sg.is_excluded_locus(sp, ps[2], p5):
            counts[(ps[2], "-" if rev else "+")][p5] += 1.0
            stats["n_dev_mapq30"] += 1
    t.join()
    if bt2.wait() != 0:
        raise RuntimeError(f"bowtie2 TL-seq failed: {(bt2.stderr.read() if bt2.stderr else '')[:300]}")
    return {k: dict(v) for k, v in counts.items()}, stats


def stage_scer_r64(sg: SplitGuard, threads: int = 6) -> dict[str, Any]:
    t0, sp = time.time(), "scer_R64"
    bt2, fa, genes, raw, calls, ctss2, rs = load_anchor_promoters(sp, sg, "ScerYPD.1.ctss", "ScerYPD.2.ctss", SCER_CMAP, "yeastss", threads)
    tl_m, tl_st, tl_reps = defaultdict(lambda: defaultdict(float)), {}, []
    for run in ("SRR5681110", "SRR5681112"):
        fq = download_file(URLS[f"{run}.fastq.gz"], SCRATCH_DIR / f"{run}.fastq.gz")
        try:
            cm, st = stream_tlseq_5prime(fq, bt2_prefix=bt2, sp=sp, sg=sg, threads=threads)
            tl_st[run] = st
            tl_reps.append(cm)
            for k, pm in cm.items():
                for p0, w in pm.items():
                    tl_m[k][p0] += w
        finally:
            if fq.exists():
                fq.unlink()
    tl_g = {c.gene_id: c for c in fast_call_tss_clusters(tl_m, genes=genes, fasta_seqs=fa)}
    tl_p0, tl_d, dv = np.full(len(calls), -1, dtype=np.int64), np.full(len(calls), np.nan), []
    for i, c in enumerate(calls):
        tc = tl_g.get(c.gene_id)
        if tc is not None and tc.chrom == c.chrom and tc.strand == c.strand:
            tl_p0[i], db = tc.tss_pos0, (float(tc.tss_pos0 - c.tss_pos0) if c.strand == "+" else float(c.tss_pos0 - tc.tss_pos0))
            tl_d[i] = db
            dv.append(db)
    da, ad = np.asarray(dv, dtype=np.float64), np.abs(np.asarray(dv, dtype=np.float64))
    tl_conc = {
        "n_shared_dev_promoters": int(da.size), "median_signed_delta_bp": float(np.median(da)) if da.size else float("nan"), "median_abs_delta_bp": float(np.median(ad)) if da.size else float("nan"),
        "iqr_signed_delta_bp": float(np.quantile(da, 0.75) - np.quantile(da, 0.25)) if da.size else float("nan"), "iqr_abs_delta_bp": float(np.quantile(ad, 0.75) - np.quantile(ad, 0.25)) if da.size else float("nan"),
        "pct_exact_0bp": float(100.0 * np.mean(ad == 0.0)) if da.size else 0.0, "pct_within_3bp": float(100.0 * np.mean(ad <= 3.0)) if da.size else 0.0,
        "tlseq_rep1_vs_rep2": {k: v for k, v in evaluate_frame_repsplit(fast_call_tss_clusters(tl_reps[0], genes=genes, fasta_seqs=fa), tl_reps[1]).items() if k not in ("shifts_bp", "confirmed_gene_ids")},
        "tlseq_alignment_stats": tl_st,
    }
    anchors, offsets, mats, quanta = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls], np.arange(-500, 501, dtype=np.int32), [], {}
    for fn in ("GSM2561057_Dyads_H3_CC_rep_1.bw", "GSM2561058_Dyads_H3_CC_rep_2.bw", "GSM2561059_Dyads_H3_CC_rep_3.bw"):
        rdr = PureBigWigReader(SCER_BW_DIR / fn, chrom_map=SCER_CMAP, recover_int=True)
        try:
            mats.append(extract_bigwig_dyad_profiles(SCER_BW_DIR / fn, anchors, species_key=sp, split_guard=sg, half_win=500, bw_reader=rdr)["dyad_profiles"])
            quanta[fn] = rdr.quantum
        finally:
            rdr.close()
    h1, h2, npz = mats[0], mats[1] + mats[2], build_base_npz(sp, calls, ctss2, rs, offsets)
    sh = np.isfinite(npz["tss_rep_shift_bp"]) & (np.abs(npz["tss_rep_shift_bp"]) <= 3.0)
    npz.update({"chem_dyad_half1": h1.astype(np.float32), "chem_dyad_half2": h2.astype(np.float32), "chem_dyad_rep2": mats[1].astype(np.float32), "chem_dyad_rep3": mats[2].astype(np.float32), "tss_tlseq_pos0": tl_p0, "tss_tlseq_delta_bp": tl_d})
    out_npz = STAGED_DIR / "scer_R64_dev.npz"
    np.savez_compressed(out_npz, **npz)
    return {
        "species_key": sp, "exposure_role": "WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY", "staged_npz": str(out_npz),
        "n_dev_genes_parsed": len(genes), "n_raw_tss_calls": len(raw), "n_nonoverlapping_dev_promoters": len(calls), "n_100kb_blocks": len({f"{c.chrom}:{c.tss_pos0 // 100000}" for c in calls}),
        "frame_repsplit": {k: v for k, v in rs.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "cage_vs_tlseq_concordance": tl_conc, "h3q85c_bw_quanta": quanta,
        "stage1a_ceiling": evaluate_stage1a_ceiling(offsets, h1, h2, tss_rep_shifts_bp=rs["shifts_bp"], is_chemical_or_benzonase=True),
        "stage1a_ceiling_sharp_tss_le3bp": evaluate_stage1a_ceiling(offsets, h1[sh], h2[sh], tss_rep_shifts_bp=npz["tss_rep_shift_bp"][sh], is_chemical_or_benzonase=True),
        "elapsed_sec": round(time.time() - t0, 2),
    }


def extract_spom_h4s48c(path: Path, anchors: Sequence[PromoterAnchor], *, sg: SplitGuard, half_win: int = 500) -> tuple[np.ndarray, np.ndarray, dict[str, int]]:
    safe, by_c = check_path_allowed(path), defaultdict(list)
    for i, a in enumerate(anchors):
        if sg.is_dev_chrom("spom", a.chrom):
            by_c[a.chrom].append((a.tss_pos0, i, a.strand))
    for c in by_c:
        by_c[c].sort(key=lambda t: t[0])
    tss_s, st = {c: [t[0] for t in lst] for c, lst in by_c.items()}, {"n_lines": 0, "n_dev_cuts": 0}
    h_cen, h_raw = np.zeros((len(anchors), 2 * half_win + 1)), np.zeros((len(anchors), 2 * half_win + 1))
    proc = subprocess.Popen(["gzip", "-dc", str(safe)], stdout=subprocess.PIPE, text=True)
    if proc.stdout is None:
        raise RuntimeError(f"Failed gzip -dc on {safe}")
    for line in proc.stdout:
        st["n_lines"] += 1
        ps = line.split()
        chrom = SPOM_CMAP.get(ps[1]) if len(ps) >= 5 else None
        if chrom is None or not sg.is_dev_chrom("spom", chrom) or chrom not in by_c:
            continue
        # H4S48C inner primary cuts (D-1 on +, D+1 on -, lag=+2): shift + by +1, - by -1 -> canonical pi dyad phase
        cut0, m2x = (int(ps[3]) - 1, 2 * (int(ps[3]) - 1) + 2) if ps[2] == "+" else ((int(ps[4]) - 1, 2 * (int(ps[4]) - 1) - 2) if ps[2] == "-" else (-1, 0))
        if cut0 >= 0:
            st["n_dev_cuts"] += 1
            _accumulate_mid2x_into_hist(h_cen, by_c[chrom], tss_s[chrom], m2x, 1.0, half_win, "split")
            _accumulate_mid2x_into_hist(h_raw, by_c[chrom], tss_s[chrom], 2 * cut0, 1.0, half_win, "split")
    if proc.wait() != 0:
        raise RuntimeError(f"gzip -dc failed on {safe}")
    return h_cen, h_raw, st


def stage_spom(sg: SplitGuard, threads: int = 6) -> dict[str, Any]:
    t0, sp = time.time(), "spom"
    _bt2, _fa, genes, raw, calls, ctss2, rs = load_anchor_promoters(sp, sg, "Spom1.ctss", "Spom2.ctss", SPOM_CMAP, "yeastss", threads)
    anchors, offsets = [PromoterAnchor(c.gene_id, c.chrom, c.strand, c.tss_pos0) for c in calls], np.arange(-500, 501, dtype=np.int32)
    h1_c, h1_r, st1 = extract_spom_h4s48c(SPOM_EXP1, anchors, sg=sg)
    exp2 = download_file(URLS["GSM1142338_Spombe_Exp2_alignment.txt.gz"], SCRATCH_DIR / "GSM1142338_Spombe_Exp2_alignment.txt.gz")
    try:
        h2_c, h2_r, st2 = extract_spom_h4s48c(exp2, anchors, sg=sg)
    finally:
        if exp2.exists():
            exp2.unlink()
    npz = build_base_npz(sp, calls, ctss2, rs, offsets)
    sh = np.isfinite(npz["tss_rep_shift_bp"]) & (np.abs(npz["tss_rep_shift_bp"]) <= 3.0)
    npz.update({"chem_dyad_half1": h1_c.astype(np.float32), "chem_dyad_half2": h2_c.astype(np.float32), "chem_raw_cut_half1": h1_r.astype(np.float32), "chem_raw_cut_half2": h2_r.astype(np.float32)})
    out_npz = STAGED_DIR / "spom_calib.npz"
    np.savez_compressed(out_npz, **npz)
    return {
        "species_key": sp, "exposure_role": "WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY", "staged_npz": str(out_npz),
        "n_dev_genes_parsed": len(genes), "n_raw_tss_calls": len(raw), "n_nonoverlapping_dev_promoters": len(calls), "n_100kb_blocks": len({f"{c.chrom}:{c.tss_pos0 // 100000}" for c in calls}),
        "frame_repsplit": {k: v for k, v in rs.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "h4s48c_alignment_stats": {"exp1": st1, "exp2": st2},
        "stage1a_ceiling": evaluate_stage1a_ceiling(offsets, h1_c, h2_c, tss_rep_shifts_bp=rs["shifts_bp"], is_chemical_or_benzonase=True),
        "stage1a_ceiling_unshifted_cuts": evaluate_stage1a_ceiling(offsets, h1_r, h2_r, tss_rep_shifts_bp=rs["shifts_bp"], is_chemical_or_benzonase=True),
        "stage1a_ceiling_sharp_tss_le3bp": evaluate_stage1a_ceiling(offsets, h1_c[sh], h2_c[sh], tss_rep_shifts_bp=npz["tss_rep_shift_bp"][sh], is_chemical_or_benzonase=True),
        "elapsed_sec": round(time.time() - t0, 2),
    }


def stream_pe_mnase_run(run: str, *, bt2: Path, sp: str, sg: SplitGuard, by_c: Mapping[str, Sequence[tuple[int, int, str]]], tss_s: Mapping[str, Sequence[int]], core_h: np.ndarray, mono_h: np.ndarray, flen_h: np.ndarray, half_win: int = 500, threads: int = 6) -> dict[str, int]:
    t0 = time.time()
    r1, r2 = download_file(URLS[f"{run}_1.fastq.gz"], SCRATCH_DIR / f"{run}_1.fastq.gz"), download_file(URLS[f"{run}_2.fastq.gz"], SCRATCH_DIR / f"{run}_2.fastq.gz")
    st, c2i, seen = {"n_dev_r1_mapq30": 0, "n_inward_120_170": 0, "n_inward_142_152": 0, "n_pcr_dups": 0}, {c: i for i, c in enumerate(sorted(by_c))}, set()
    try:
        bt = subprocess.Popen([BT2_BIN, "-p", str(threads), "--no-mixed", "--no-discordant", "-X", "500", "-x", str(bt2), "-1", str(r1), "-2", str(r2)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if bt.stdout is None:
            raise RuntimeError(f"Failed bowtie2 stdout for {run}")
        for line in bt.stdout:
            if line.startswith("@"):
                continue
            ps = line.rstrip("\n").split("\t")
            if len(ps) < 11 or not sg.is_dev_chrom(sp, ps[2]):
                continue
            chrom, flag, tlen = ps[2], int(ps[1]), int(ps[8])
            av, xv, _ = parse_sam_optional_tags(ps[11:])
            if (flag & 0x90C) or not (flag & 0x40) or not (flag & 0x2) or int(ps[4]) < 30 or (av is not None and xv is not None and (av - xv) < 10) or ps[6] not in ("=", chrom) or not (0 < abs(tlen) <= 500):
                continue
            rev, mrev = bool(flag & 0x10), bool(flag & 0x20)
            if (rev == mrev) or (not rev and tlen <= 0) or (rev and tlen >= 0):
                continue
            pos0, flen = int(ps[3]) - 1, abs(tlen)
            s0, e0 = (pos0, pos0 + flen) if not rev else (pos0 + parse_cigar_stats(ps[5])[0] - flen, pos0 + parse_cigar_stats(ps[5])[0])
            if s0 < 0 or e0 <= s0:
                continue
            st["n_dev_r1_mapq30"] += 1
            if flen < flen_h.size:
                flen_h[flen] += 1
            in_m, in_c = 120 <= flen <= 170, 142 <= flen <= 152
            if not (in_m or in_c) or chrom not in by_c:
                continue
            mid2x, tsl = s0 + e0 - 1, tss_s[chrom]
            if bisect.bisect_left(tsl, mid2x // 2 - half_win - 1) >= bisect.bisect_right(tsl, mid2x // 2 + half_win + 1):
                continue
            key = (c2i[chrom] << 42) | (s0 << 10) | flen
            if key in seen:
                st["n_pcr_dups"] += 1
                continue
            seen.add(key)
            if in_m:
                st["n_inward_120_170"] += 1
                _accumulate_mid2x_into_hist(mono_h, by_c[chrom], tsl, mid2x, 1.0, half_win, "split")
            if in_c:
                st["n_inward_142_152"] += 1
                _accumulate_mid2x_into_hist(core_h, by_c[chrom], tsl, mid2x, 1.0, half_win, "split")
        if bt.wait() != 0:
            raise RuntimeError(f"bowtie2 failed on {run}: {(bt.stderr.read() if bt.stderr else '')[:300]}")
    finally:
        for p in (r1, r2):
            if p.exists():
                p.unlink()
    st["elapsed_sec"] = int(round(time.time() - t0))
    return st


def compute_naked_dna_bias(offsets: np.ndarray, ch1: np.ndarray, ch2: np.ndarray, nh1: np.ndarray, nh2: np.ndarray, flen_n: np.ndarray, lo_l: int, hi_l: int, win: tuple[float, float] = (20.0, 160.0)) -> dict[str, float]:
    wm = (offsets >= win[0]) & (offsets <= win[1])
    ow, basis = offsets[wm].astype(np.float64), np.exp(2j * np.pi * offsets[wm].astype(np.float64) / PERIOD_ROT_BP)
    ca, na = np.sum(ch1[:, wm] + ch2[:, wm], axis=0), np.sum(nh1[:, wm] + nh2[:, wm], axis=0)
    cn, nn, z = ca / max(float(np.sum(ca)), 1.0), na / max(float(np.sum(na)), 1.0), (ow - np.mean(ow)) / max(float(np.std(ow)), 1.0)
    X = np.column_stack([np.ones_like(z), z, z * z, z * z * z])
    uc_a, un_a = complex(np.dot(cn - X @ np.linalg.lstsq(X, cn, rcond=None)[0], basis)), complex(np.dot(nn - X @ np.linalg.lstsq(X, nn, rcond=None)[0], basis))
    agg_amp, agg_proj = (float(abs(un_a) / abs(uc_a)), float(np.real(un_a * np.conj(uc_a)) / (abs(uc_a) ** 2))) if abs(uc_a) > 1e-15 else (0.0, 0.0)
    mc, mn = np.sum(ch1[:, wm] + ch2[:, wm], axis=1), np.sum(nh1[:, wm] + nh2[:, wm], axis=1)
    val = (mc >= 10.0) & (mn >= 5.0)
    nv, unb_proj, r_ph, r_mn = int(np.sum(val)), float("nan"), 0.0, 0.0
    if nv >= 20:
        pc, pn = (ch1[val][:, wm] + ch2[val][:, wm]) / mc[val, None], (nh1[val][:, wm] + nh2[val][:, wm]) / mn[val, None]
        uc, un = pc @ basis, pn @ basis
        ucc, unc = uc - np.mean(uc), un - np.mean(un)
        den = float(np.sqrt(np.sum(np.abs(ucc) ** 2) * np.sum(np.abs(unc) ** 2)))
        r_ph = float(np.real(np.sum(ucc * np.conj(unc))) / den) if den > 0.0 else 0.0
        m1, m2 = np.sum(ch1[val][:, wm], axis=1), np.sum(ch2[val][:, wm], axis=1)
        bc = (m1 >= 5.0) & (m2 >= 5.0)
        if int(np.sum(bc)) >= 20:
            u1, u2 = (ch1[val][bc][:, wm] / m1[bc, None]) @ basis, (ch2[val][bc][:, wm] / m2[bc, None]) @ basis
            u1c, u2c, unb = u1 - np.mean(u1), u2 - np.mean(u2), un[bc] - np.mean(un[bc])
            sv, cc = float(np.real(np.mean(u1c * np.conj(u2c)))), 0.5 * float(np.real(np.mean(u1c * np.conj(unb)) + np.mean(u2c * np.conj(unb))))
            unb_proj = (cc / sv) if sv > 1e-8 else float("nan")
        yc, yn = pc @ ow, pn @ ow
        r_mn = float(np.corrcoef(yc, yn)[0, 1]) if (np.std(yc) > 0 and np.std(yn) > 0) else 0.0
    ls, ws = np.arange(lo_l, hi_l + 1, dtype=np.float64), flen_n[lo_l : hi_l + 1].astype(np.float64)
    emp_2cos = float(np.sum(ws * 2.0 * np.cos(np.pi * ls / PERIOD_ROT_BP)) / np.sum(ws)) if np.sum(ws) > 0 else float("nan")
    cands = [max(0.0, agg_proj), max(0.0, r_ph)] + ([max(0.0, unb_proj)] if math.isfinite(unb_proj) else [])
    return {
        "n_valid_promoters": float(nv), "aggregate_10p3_amp_ratio": agg_amp, "aggregate_10p3_proj_frac": agg_proj,
        "per_promoter_phasor_r": r_ph, "per_promoter_unbiased_proj_frac": unb_proj if math.isfinite(unb_proj) else -1.0,
        "per_promoter_mean_pos_r": r_mn, "empirical_2cos_pi_L_over_10p3": emp_2cos, "conservative_bias_fraction": float(max(cands)),
    }


def stage_atha_tair10(sg: SplitGuard, threads: int = 6, leaf_runs_per_rep: int = 1) -> dict[str, Any]:
    t0, sp = time.time(), "atha_TAIR10"
    bt2, _fa, genes, raw, calls, ctss2, rs = load_anchor_promoters(sp, sg, "GSM7439213_atha_leaf_csRNA_r1.bed.gz", "GSM7439214_atha_leaf_csRNA_r2.bed.gz", ATHA_CMAP, "bed6", threads)
    by_c: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for i, c in enumerate(calls):
        by_c[c.chrom].append((c.tss_pos0, i, c.strand))
    for c in by_c:
        by_c[c].sort(key=lambda t: t[0])
    tss_s, offsets = {c: [t[0] for t in lst] for c, lst in by_c.items()}, np.arange(-500, 501, dtype=np.int32)
    c1, c2, m1, m2, nc1, nc2, nm1, nm2 = [np.zeros((len(calls), offsets.size)) for _ in range(8)]
    fl_l, fl_n = np.zeros(501, dtype=np.int64), np.zeros(501, dtype=np.int64)
    r1_r, r2_r, r_st = ("SRR1727533", "SRR1727534")[:leaf_runs_per_rep], ("SRR1727535", "SRR1727536")[:leaf_runs_per_rep], {}
    for run, cd, md, fd in [(r, c1, m1, fl_l) for r in r1_r] + [(r, c2, m2, fl_l) for r in r2_r] + [("SRR1727541", nc1, nm1, fl_n), ("SRR1727542", nc2, nm2, fl_n)]:
        r_st[run] = stream_pe_mnase_run(run, bt2=bt2, sp=sp, sg=sg, by_c=by_c, tss_s=tss_s, core_h=cd, mono_h=md, flen_h=fd, threads=threads)
    b_core, b_mono, npz = compute_naked_dna_bias(offsets, c1, c2, nc1, nc2, fl_n, 142, 152), compute_naked_dna_bias(offsets, m1, m2, nm1, nm2, fl_n, 120, 170), build_base_npz(sp, calls, ctss2, rs, offsets)
    sh = np.isfinite(npz["tss_rep_shift_bp"]) & (np.abs(npz["tss_rep_shift_bp"]) <= 3.0)
    npz.update({"core_142_152_half1": c1.astype(np.float32), "core_142_152_half2": c2.astype(np.float32), "mono_120_170_half1": m1.astype(np.float32), "mono_120_170_half2": m2.astype(np.float32), "naked_core_142_152_half1": nc1.astype(np.float32), "naked_core_142_152_half2": nc2.astype(np.float32), "naked_mono_120_170_half1": nm1.astype(np.float32), "naked_mono_120_170_half2": nm2.astype(np.float32), "leaf_frag_len_hist": fl_l, "naked_frag_len_hist": fl_n})
    out_npz = STAGED_DIR / "atha_gse64397_calib.npz"
    np.savez_compressed(out_npz, **npz)
    return {
        "species_key": sp, "exposure_role": "WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY", "staged_npz": str(out_npz), "leaf_runs_used": {"rep1": list(r1_r), "rep2": list(r2_r), "naked": ["SRR1727541", "SRR1727542"]},
        "n_dev_genes_parsed": len(genes), "n_raw_tss_calls": len(raw), "n_nonoverlapping_dev_promoters": len(calls), "n_100kb_blocks": len({f"{c.chrom}:{c.tss_pos0 // 100000}" for c in calls}),
        "frame_repsplit": {k: v for k, v in rs.items() if k not in ("shifts_bp", "confirmed_gene_ids")}, "mnase_alignment_stats": r_st, "naked_dna_bias_core_142_152": b_core, "naked_dna_bias_mono_120_170": b_mono,
        "stage1a_ceiling": evaluate_stage1a_ceiling(offsets, m1, m2, counts_core_half1=c1, counts_core_half2=c2, tss_rep_shifts_bp=rs["shifts_bp"], naked_dna_bias_fraction=b_core["conservative_bias_fraction"], is_chemical_or_benzonase=False),
        "stage1a_ceiling_sharp_tss_le3bp": evaluate_stage1a_ceiling(offsets, m1[sh], m2[sh], counts_core_half1=c1[sh], counts_core_half2=c2[sh], tss_rep_shifts_bp=npz["tss_rep_shift_bp"][sh], naked_dna_bias_fraction=b_core["conservative_bias_fraction"], is_chemical_or_benzonase=False),
        "elapsed_sec": round(time.time() - t0, 2),
    }


def recompute_ceilings_from_staged(payload: dict[str, Any]) -> None:
    for sp, fn, is_chem in (("scer_R64", "scer_R64_dev.npz", True), ("spom", "spom_calib.npz", True), ("atha_TAIR10", "atha_gse64397_calib.npz", False)):
        p = STAGED_DIR / fn
        if not p.is_file() or sp not in payload.get("anchors", {}):
            continue
        with np.load(p, allow_pickle=False) as d:
            offs, rs, sh = d["offsets_bp"], d["repsplit_shifts_bp"], np.isfinite(d["tss_rep_shift_bp"]) & (np.abs(d["tss_rep_shift_bp"]) <= 3.0)
            if is_chem:
                h1, h2 = d["chem_dyad_half1"].astype(np.float64), d["chem_dyad_half2"].astype(np.float64)
                payload["anchors"][sp]["stage1a_ceiling"] = evaluate_stage1a_ceiling(offs, h1, h2, tss_rep_shifts_bp=rs, is_chemical_or_benzonase=True)
                payload["anchors"][sp]["stage1a_ceiling_sharp_tss_le3bp"] = evaluate_stage1a_ceiling(offs, h1[sh], h2[sh], tss_rep_shifts_bp=d["tss_rep_shift_bp"][sh], is_chemical_or_benzonase=True)
            else:
                m1, m2, c1, c2 = d["mono_120_170_half1"].astype(np.float64), d["mono_120_170_half2"].astype(np.float64), d["core_142_152_half1"].astype(np.float64), d["core_142_152_half2"].astype(np.float64)
                bc = compute_naked_dna_bias(offs, c1, c2, d["naked_core_142_152_half1"].astype(np.float64), d["naked_core_142_152_half2"].astype(np.float64), d["naked_frag_len_hist"], 142, 152)
                bm = compute_naked_dna_bias(offs, m1, m2, d["naked_mono_120_170_half1"].astype(np.float64), d["naked_mono_120_170_half2"].astype(np.float64), d["naked_frag_len_hist"], 120, 170)
                payload["anchors"][sp].update({"naked_dna_bias_core_142_152": bc, "naked_dna_bias_mono_120_170": bm})
                payload["anchors"][sp]["stage1a_ceiling"] = evaluate_stage1a_ceiling(offs, m1, m2, counts_core_half1=c1, counts_core_half2=c2, tss_rep_shifts_bp=rs, naked_dna_bias_fraction=bc["conservative_bias_fraction"], is_chemical_or_benzonase=False)
                payload["anchors"][sp]["stage1a_ceiling_sharp_tss_le3bp"] = evaluate_stage1a_ceiling(offs, m1[sh], m2[sh], counts_core_half1=c1[sh], counts_core_half2=c2[sh], tss_rep_shifts_bp=d["tss_rep_shift_bp"][sh], naked_dna_bias_fraction=bc["conservative_bias_fraction"], is_chemical_or_benzonase=False)


def wipe_scratch_dir() -> int:
    if SCRATCH_DIR.is_dir():
        for p in list(SCRATCH_DIR.iterdir()):
            shutil.rmtree(p) if p.is_dir() else p.unlink()
    return sum((Path(r) / f).stat().st_size for r, _d, fs in os.walk(SCRATCH_DIR) for f in fs) if SCRATCH_DIR.is_dir() else 0


def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Stage P2 compact calibration anchors (blinded Stage 1A).")
    ap.add_argument("--species", nargs="*", default=["scer_R64", "spom", "atha_TAIR10"], choices=["scer_R64", "spom", "atha_TAIR10"])
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--atha-leaf-runs-per-rep", type=int, default=1, choices=[1, 2])
    ap.add_argument("--recompute-ceilings-only", action="store_true")
    ap.add_argument("--keep-scratch", action="store_true")
    args = ap.parse_args(argv)
    os.environ["OMP_NUM_THREADS"] = "1"
    sg = SplitGuard()
    for d in (STAGED_DIR, SCRATCH_DIR, OUT_JSON.parent):
        d.mkdir(parents=True, exist_ok=True)
    payload: dict[str, Any] = json.loads(OUT_JSON.read_text(encoding="utf-8")) if OUT_JSON.is_file() else {}
    payload.setdefault("stage", "STAGE_1A_BLINDED_CALIBRATION_ANCHORS")
    payload.setdefault("blinded_to_sequence_features", True)
    payload.setdefault("anchors", {})
    if args.recompute_ceilings_only:
        recompute_ceilings_from_staged(payload)
    else:
        for sp in args.species:
            payload["anchors"][sp] = stage_scer_r64(sg, args.threads) if sp == "scer_R64" else (stage_spom(sg, args.threads) if sp == "spom" else stage_atha_tair10(sg, args.threads, args.atha_leaf_runs_per_rep))
            OUT_JSON.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if not args.keep_scratch:
        payload["scratch_remaining_bytes"] = wipe_scratch_dir()
    OUT_JSON.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
