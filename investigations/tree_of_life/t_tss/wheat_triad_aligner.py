"""Hexaploid bread wheat (IWGSC CS RefSeq v2.1) genespace, 4-shard, 50-mer mask, and triad aligner.

Outcome-blind reference prep (21-chrom + Un genespace, 4-shard 32-bit genome split,
exact genome-wide 14.55 Gb 50-mer/35-mer uniqueness mask, collinear 1:1:1 A:B:D DEV triads)
plus Frame-H external flank-anchored triad alignment with rank-2 Helmert contrasts.

Strictly DEV-only for biological outcomes via first-line ``SplitGuard.is_dev_chrom`` checks
(Groups 5,6 VAULT_FINAL 100% sealed; zero pos_lab evaluation; zero AST ``assert`` statements).
"""
from __future__ import annotations

import bisect, gzip, json, struct, subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping, Sequence
import numpy as np

from investigations.tree_of_life.t_tss.guard import SplitGuard, check_path_allowed
from investigations.tree_of_life.t_tss.pos_lab_bridge import build_promoter_holes_half_open
from investigations.tree_of_life.t_tss.starts_adapter import (
    TSSCall, _weighted_iqr_5p_to_3p, cds_intervals_to_relative_half_open, open_text_file, reverse_complement,
)
from investigations.tree_of_life.t_tss.yeast_frame_h_aligner import _affine_nw_block, _find_collinear_anchors

_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_MAP = {a + b + c: _AA[i] for i, (a, b, c) in enumerate((x, y, z) for x in "TCAG" for y in "TCAG" for z in "TCAG")}

WHEAT_CHROM_META: dict[str, tuple[int, str]] = {
    "NC_057794.1": (1, "A"), "NC_057795.1": (1, "B"), "NC_057796.1": (1, "D"),
    "NC_057797.1": (2, "A"), "NC_057798.1": (2, "B"), "NC_057799.1": (2, "D"),
    "NC_057800.1": (3, "A"), "NC_057801.1": (3, "B"), "NC_057802.1": (3, "D"),
    "NC_057803.1": (4, "A"), "NC_057804.1": (4, "B"), "NC_057805.1": (4, "D"),
    "NC_057806.1": (5, "A"), "NC_057807.1": (5, "B"), "NC_057808.1": (5, "D"),
    "NC_057809.1": (6, "A"), "NC_057810.1": (6, "B"), "NC_057811.1": (6, "D"),
    "NC_057812.1": (7, "A"), "NC_057813.1": (7, "B"), "NC_057814.1": (7, "D"),
}
DEV_HOMOEOLOGOUS_GROUPS: tuple[int, ...] = (1, 2, 3, 4, 7)

# Balanced 4-shard 32-bit partition of all 14.55 Gb (each shard 3.55-3.70 Gb < 3.80 Gb)
SHARD_ASSIGNMENT: dict[str, int] = {
    "NC_057801.1": 0, "NC_057798.1": 0, "NC_057797.1": 0, "NC_057814.1": 0, "NC_057794.1": 0,
    "NC_057813.1": 1, "NC_057803.1": 1, "NC_057800.1": 1, "NC_057810.1": 1, "NC_057802.1": 1,
    "NC_057812.1": 2, "NC_057807.1": 2, "NC_057806.1": 2, "NC_057795.1": 2, "NC_057804.1": 2,
    "NC_057799.1": 3, "NC_057809.1": 3, "NC_057808.1": 3, "NC_057805.1": 3, "NC_057796.1": 3, "NC_057811.1": 3,
}

# Exact 0-collision (100-bit / 70-bit) C scanner across 14.55 Gb shards (<2 GiB RAM, ~40s)
_GW_KMER_C_SRC = r"""
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <pthread.h>
typedef unsigned __int128 u128;
static int8_t BM[256]; static u128 *KEYS=NULL, KMASK=0; static uint8_t *CNT=NULL, *BLM=NULL;
static size_t NK=0; static uint64_t BMASK=0; static int KMER=50;
static inline uint64_t mix64(u128 v){uint64_t x=(uint64_t)v^(uint64_t)(v>>64)*0x9e3779b97f4a7c15ULL; x^=x>>30; x*=0xbf58476d1ce4e5b9ULL; x^=x>>27; x*=0x94d049bb133111ebULL; return x^(x>>31);}
static int cmp128(const void *a,const void *b){u128 x=*(const u128*)a,y=*(const u128*)b; return (x<y)?-1:(x>y?1:0);}
static inline void bset(uint64_t h){uint64_t a=h&BMASK,b=(h>>31)&BMASK; BLM[a>>3]|=(uint8_t)(1u<<(a&7)); BLM[b>>3]|=(uint8_t)(1u<<(b&7));}
static inline int bhas(uint64_t h){uint64_t a=h&BMASK,b=(h>>31)&BMASK; return ((BLM[a>>3]>>(a&7))&1u)&&((BLM[b>>3]>>(b&7))&1u);}
static inline ssize_t bfind(u128 k){size_t l=0,r=NK; while(l<r){size_t m=l+((r-l)>>1); if(KEYS[m]<k)l=m+1; else if(KEYS[m]>k)r=m; else return (ssize_t)m;} return -1;}
typedef struct{const char *p; uint64_t nb;} TA;
static void *scan_th(void *ap){
  TA *a=(TA*)ap; FILE *fp=fopen(a->p,"rb"); if(!fp) return NULL;
  uint8_t *buf=(uint8_t*)malloc(1<<20); u128 f=0,r=0; int v=0,ih=0,sr=2*(KMER-1); uint64_t nb=0; size_t nr;
  while((nr=fread(buf,1,1<<20,fp))>0) for(size_t i=0;i<nr;++i){
    uint8_t c=buf[i]; if(ih){if(c=='\n')ih=0; continue;}
    if(c=='>'){ih=1;v=0;f=0;r=0;continue;} if(c=='\n'||c=='\r') continue;
    int8_t b=BM[c]; if(b<0){v=0;f=0;r=0;continue;} nb++;
    f=((f<<2)|(u128)(uint8_t)b)&KMASK; r=(r>>2)|((u128)(uint8_t)(3-b)<<sr);
    if(++v>=KMER){u128 k=(f<r)?f:r; if(bhas(mix64(k))){ssize_t ix=bfind(k); if(ix>=0 && __atomic_load_n(&CNT[ix],__ATOMIC_RELAXED)<250) __atomic_fetch_add(&CNT[ix],1,__ATOMIC_RELAXED);}}
  }
  a->nb=nb; free(buf); fclose(fp); return NULL;
}
int main(int argc,char **argv){
  if(argc<5) return 2; KMER=atoi(argv[1]); KMASK=((u128)1<<(2*KMER))-1; int sr=2*(KMER-1);
  memset(BM,-1,256); BM['A']=BM['a']=0; BM['C']=BM['c']=1; BM['G']=BM['g']=2; BM['T']=BM['t']=3;
  FILE *qf=fopen(argv[2],"rb"); if(!qf) return 2;
  size_t cap=1<<23,cnt=0,lcap=0; u128 *raw=(u128*)malloc(cap*sizeof(u128)); char *ln=NULL; ssize_t ll;
  while((ll=getline(&ln,&lcap,qf))>0){
    if(ln[0]=='>') continue; u128 f=0,r=0; int v=0;
    for(ssize_t i=0;i<ll;++i){int8_t b=BM[(uint8_t)ln[i]]; if(b<0){if(ln[i]!='\n'&&ln[i]!='\r'){v=0;f=0;r=0;} continue;}
      f=((f<<2)|(u128)(uint8_t)b)&KMASK; r=(r>>2)|((u128)(uint8_t)(3-b)<<sr);
      if(++v>=KMER){if(cnt==cap){cap+=cap>>1; raw=(u128*)realloc(raw,cap*sizeof(u128));} raw[cnt++]=(f<r)?f:r;}}
  }
  fclose(qf); qsort(raw,cnt,sizeof(u128),cmp128);
  size_t u=0; for(size_t i=0;i<cnt;++i) if(!u||raw[i]!=raw[u-1]) raw[u++]=raw[i];
  KEYS=(u128*)realloc(raw,(u?u:1)*sizeof(u128)); NK=u; CNT=(uint8_t*)calloc(NK?NK:1,1);
  uint64_t bb=1ULL<<31; BMASK=bb-1; BLM=(uint8_t*)calloc((size_t)(bb>>3),1);
  for(size_t i=0;i<NK;++i) bset(mix64(KEYS[i]));
  int ns=argc-4; pthread_t *ths=(pthread_t*)malloc((size_t)ns*sizeof(pthread_t)); TA *ta=(TA*)calloc((size_t)ns,sizeof(TA));
  for(int s=0;s<ns;++s){ta[s].p=argv[4+s]; pthread_create(&ths[s],NULL,scan_th,&ta[s]);}
  uint64_t tb=0; for(int s=0;s<ns;++s){pthread_join(ths[s],NULL); tb+=ta[s].nb;}
  free(ths); free(ta); free(BLM);
  qf=fopen(argv[2],"rb"); FILE *of=fopen(argv[3],"wb"); uint32_t si=0;
  while((ll=getline(&ln,&lcap,qf))>0){
    if(ln[0]=='>') continue; size_t sl=0; while(sl<(size_t)ll&&ln[sl]!='\n'&&ln[sl]!='\r') sl++;
    uint8_t *ob=(uint8_t*)calloc(sl?sl:1,1); u128 f=0,r=0; int v=0;
    for(size_t i=0;i<sl;++i){int8_t b=BM[(uint8_t)ln[i]]; if(b<0){v=0;f=0;r=0;continue;}
      f=((f<<2)|(u128)(uint8_t)b)&KMASK; r=(r>>2)|((u128)(uint8_t)(3-b)<<sr);
      if(++v>=KMER){ssize_t ix=bfind((f<r)?f:r); ob[i-(size_t)KMER+1]=(ix>=0)?CNT[ix]:255;}}
    uint32_t ul=(uint32_t)sl; fwrite(&ul,4,1,of); if(ul) fwrite(ob,1,ul,of); free(ob); si++;
  }
  fclose(qf); fclose(of); free(ln); free(KEYS); free(CNT);
  printf("k=%d n_seqs=%u n_unique_kmers=%zu genome_bases=%llu\n",KMER,si,NK,(unsigned long long)tb); return 0;
}
"""


@dataclass(frozen=True)
class WheatGene:
    """Protein-coding gene on a DEV wheat chromosome with 5'-UTR and merged CDS intervals."""

    gene_id: str
    chrom: str
    group: int
    subgenome: str
    strand: str
    rank_on_chrom: int
    start0: int
    end0: int
    tx_5p_positions0: tuple[int, ...]
    first_cds_base0: int
    cds_intervals_0: tuple[tuple[int, int], ...]


def parse_wheat_gff_all_and_dev(
    gff_path: str | Path, *, chrom_lengths: Mapping[str, int], guard: SplitGuard, flank_bp: int = 4000
) -> tuple[dict[str, list[tuple[int, int]]], list[WheatGene]]:
    """Outcome-blind GFF3 parse: merged all-21-chr+Un gene flanks AND DEV protein-coding models."""
    safe = check_path_allowed(gff_path)
    all_raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    dev_meta: dict[str, tuple[str, int, str, str, int, int]] = {}
    tx_to_gene: dict[str, str] = {}
    tx_5p: dict[str, set[int]] = defaultdict(set)
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with open_text_file(safe) as fh:
        for raw in fh:
            if not raw or raw.startswith("#") or len(ps := raw.rstrip("\n").split("\t")) < 9:
                continue
            chrom, ftype, strand = ps[0], ps[2], ps[6]
            if ftype not in ("gene", "mRNA", "CDS"):
                continue
            s0, e0 = int(ps[3]) - 1, int(ps[4])
            if e0 <= s0:
                continue
            if ftype == "gene":
                clen = chrom_lengths.get(chrom)
                all_raw[chrom].append((max(0, s0 - flank_bp), min(clen, e0 + flank_bp) if clen is not None else (e0 + flank_bp)))
                if guard.is_dev_chrom("taes_cs", chrom) and chrom in WHEAT_CHROM_META and strand in ("+", "-") and "gene_biotype=protein_coding" in ps[8]:
                    attrs = {k.strip(): v.strip() for it in ps[8].split(";") if "=" in it for k, v in (it.split("=", 1),)}
                    if (gid := attrs.get("ID", "")):
                        grp, sub = WHEAT_CHROM_META[chrom]
                        dev_meta[gid] = (chrom, grp, sub, strand, s0, e0)
                        tx_5p[gid].add(s0 if strand == "+" else e0 - 1)
            elif guard.is_dev_chrom("taes_cs", chrom) and strand in ("+", "-"):
                attrs = {k.strip(): v.strip() for it in ps[8].split(";") if "=" in it for k, v in (it.split("=", 1),)}
                if ftype == "mRNA":
                    tid, par = attrs.get("ID", ""), attrs.get("Parent", "").split(",")[0]
                    if tid and par in dev_meta:
                        tx_to_gene[tid] = par
                        tx_5p[par].add(s0 if strand == "+" else e0 - 1)
                elif ftype == "CDS":
                    par = attrs.get("Parent", "").split(",")[0]
                    if (gid := tx_to_gene.get(par, par)) in dev_meta:
                        cds_by_gene[gid].append((s0, e0))

    merged_all: dict[str, list[tuple[int, int]]] = {}
    for ch, lst in all_raw.items():
        lst.sort(); m: list[tuple[int, int]] = []
        for s, e in lst:
            if m and s <= m[-1][1]: m[-1] = (m[-1][0], max(m[-1][1], e))
            else: m.append((s, e))
        merged_all[ch] = m

    by_chrom_tmp: dict[str, list[Any]] = defaultdict(list)
    for gid, intervals in cds_by_gene.items():
        chrom, grp, sub, strand, gs0, ge0 = dev_meta[gid]
        intervals.sort(); m_cds: list[tuple[int, int]] = []
        for s, e in intervals:
            if m_cds and s <= m_cds[-1][1]: m_cds[-1] = (m_cds[-1][0], max(m_cds[-1][1], e))
            else: m_cds.append((s, e))
        first_cds = m_cds[0][0] if strand == "+" else m_cds[-1][1] - 1
        if not guard.is_excluded_locus("taes_cs", chrom, first_cds, locus_id=gid):
            by_chrom_tmp[chrom].append((gs0, gid, grp, sub, strand, gs0, ge0, tuple(sorted(tx_5p.get(gid, {first_cds}))), first_cds, tuple(m_cds)))

    dev_genes: list[WheatGene] = []
    for chrom in sorted(by_chrom_tmp):
        for rank, it in enumerate(sorted(by_chrom_tmp[chrom], key=lambda x: (x[0], x[1]))):
            dev_genes.append(WheatGene(it[1], chrom, it[2], it[3], it[4], rank, it[5], it[6], it[7], it[8], it[9]))
    return merged_all, dev_genes


def extract_wheat_references_single_pass(
    fasta_gz_path: str | Path, merged_all_genes: Mapping[str, Sequence[tuple[int, int]]], dev_genes: Sequence[WheatGene], *,
    genespace_fa: Path, shard_fastas: Sequence[Path], dev_dna_cache: Path, prom_query_fa: Path,
    guard: SplitGuard, prom_half_win: int = 700, write_shards: bool = True,
) -> dict[str, Any]:
    """Stream 14.55 Gb FASTA.gz ONCE to emit genespace, 4 shards, DEV CDS/promoters, and query FA."""
    safe_fa = check_path_allowed(fasta_gz_path)
    dev_by_chrom: dict[str, list[WheatGene]] = defaultdict(list)
    for g in dev_genes:
        if guard.is_dev_chrom("taes_cs", g.chrom):
            dev_by_chrom[g.chrom].append(g)

    for p in (genespace_fa, dev_dna_cache, prom_query_fa):
        p.parent.mkdir(parents=True, exist_ok=True)
    shard_fhs = [p.open("w", encoding="ascii") for p in shard_fastas] if write_shards else []
    gs_fh = genespace_fa.open("w", encoding="ascii") if not genespace_fa.is_file() else None
    q_fh = prom_query_fa.open("w", encoding="ascii")
    dev_aa: dict[str, str] = {}
    prom_meta: list[tuple[str, str, str, int, int]] = []
    shard_bp, gs_bp, gs_ivs, tot_bp, n_contigs = [0] * len(shard_fastas), 0, 0, 0, 0

    def _flush(cname: str, chunks: list[str]) -> None:
        nonlocal gs_bp, gs_ivs, tot_bp, n_contigs
        if not cname or not chunks:
            return
        seq = "".join(chunks).upper(); slen = len(seq); tot_bp += slen; n_contigs += 1
        if write_shards:
            si = SHARD_ASSIGNMENT.get(cname, 3); shard_bp[si] += slen; sf = shard_fhs[si]
            sf.write(f">{cname}\n")
            for pos in range(0, slen, 100): sf.write(seq[pos : pos + 100] + "\n")
        if gs_fh is not None and (ivs := merged_all_genes.get(cname)):
            for s0, e0 in ivs:
                sc, ec = max(0, s0), min(slen, e0)
                if ec <= sc: continue
                gs_fh.write(f">{cname}|{sc}|{ec}\n"); sub = seq[sc:ec]
                for pos in range(0, len(sub), 100): gs_fh.write(sub[pos : pos + 100] + "\n")
                gs_bp += ec - sc; gs_ivs += 1
        if guard.is_dev_chrom("taes_cs", cname) and (glist := dev_by_chrom.get(cname)):
            for g in glist:
                cds = "".join(seq[s0:e0] for s0, e0 in g.cds_intervals_0)
                if g.strand == "-": cds = reverse_complement(cds)
                dev_aa[g.gene_id] = "".join(_CODON_MAP.get(cds[i : i + 3], "X") for i in range(0, len(cds) - 2, 3))
                t5_lo, t5_hi = min(g.tx_5p_positions0), max(g.tx_5p_positions0)
                p_lo, p_hi = max(0, min(t5_lo, g.first_cds_base0) - prom_half_win), min(slen, max(t5_hi, g.first_cds_base0) + prom_half_win)
                if (p_hi - p_lo) > 2200:
                    anc0 = g.tx_5p_positions0[0] if g.strand == "+" else g.tx_5p_positions0[-1]
                    p_lo, p_hi = max(0, anc0 - prom_half_win), min(slen, anc0 + prom_half_win)
                q_fh.write(f">{g.gene_id}\n{seq[p_lo:p_hi]}\n")
                prom_meta.append((g.gene_id, cname, g.strand, p_lo, p_hi))

    proc = subprocess.Popen(["gzip", "-dc", str(safe_fa)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.stdout is None:
        raise RuntimeError(f"Failed to stream {safe_fa}")
    cur_name, cur_chunks = "", []
    try:
        for raw_b in proc.stdout:
            if not (ln := raw_b.decode("ascii", "ignore").strip()): continue
            if ln.startswith(">"): _flush(cur_name, cur_chunks); cur_name, cur_chunks = ln[1:].split()[0], []
            else: cur_chunks.append(ln)
        _flush(cur_name, cur_chunks)
    finally:
        proc.stdout.close(); rc = proc.wait(); q_fh.close()
        if gs_fh is not None: gs_fh.close()
        for sf in shard_fhs: sf.close()
    if rc != 0:
        raise RuntimeError(f"gzip -dc failed on {safe_fa} (rc={rc})")
    with gzip.open(dev_dna_cache, "wt", encoding="ascii") as fh:
        json.dump({"aa": dev_aa, "prom_meta": prom_meta}, fh)
    return {"n_contigs": n_contigs, "total_genome_bp": tot_bp, "genespace_bp": gs_bp, "genespace_intervals": gs_ivs, "shard_bp": shard_bp, "n_dev_proteins": len(dev_aa), "n_dev_prom_windows": len(prom_meta)}


def compute_gw_kmer_uniqueness(
    prom_query_fa: Path, shard_fastas: Sequence[Path], scratch_dir: Path, *, kmer_sizes: Sequence[int] = (50, 35)
) -> dict[int, tuple[Path, dict[str, Any]]]:
    """Compile and run exact 0-collision C scanner across all 14.55 Gb shards."""
    c_src, c_bin = scratch_dir / "gw_kmer_uniq.c", scratch_dir / "gw_kmer_uniq"
    c_src.write_text(_GW_KMER_C_SRC, encoding="ascii")
    subprocess.run(["gcc", "-O3", "-pthread", str(c_src), "-o", str(c_bin)], check=True)
    out: dict[int, tuple[Path, dict[str, Any]]] = {}
    for k in kmer_sizes:
        out_bin = scratch_dir / f"gw_uniq_k{k}.bin"
        proc = subprocess.run([str(c_bin), str(k), str(prom_query_fa), str(out_bin)] + [str(p) for p in shard_fastas], capture_output=True, text=True, check=True)
        out[int(k)] = (out_bin, dict(tok.split("=", 1) for tok in proc.stdout.strip().split() if "=" in tok))
    c_src.unlink(missing_ok=True); c_bin.unlink(missing_ok=True)
    return out


def load_gw_kmer_counts_by_gene(bin_path: Path, prom_meta: Sequence[Sequence[Any]]) -> dict[str, tuple[int, np.ndarray]]:
    """Load per-gene exact genome-wide k-mer copy-count arrays from binary output."""
    res: dict[str, tuple[int, np.ndarray]] = {}
    with bin_path.open("rb") as fh:
        for meta in prom_meta:
            if len(hdr := fh.read(4)) < 4: break
            ulen = struct.unpack("<I", hdr)[0]
            res[str(meta[0])] = (int(meta[3]), np.frombuffer(fh.read(ulen), dtype=np.uint8).copy() if ulen else np.zeros(0, dtype=np.uint8))
    return res


def load_genespace_sequences_dev(genespace_fa: Path, guard: SplitGuard) -> dict[str, tuple[list[int], list[tuple[int, int, str]]]]:
    """Load DEV-only genespace interval sequences for fast exact promoter extraction."""
    by_c: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    cur_key: tuple[str, int, int] | None = None
    chunks: list[str] = []
    with genespace_fa.open("r", encoding="ascii") as fh:
        for raw in fh:
            if not (ln := raw.strip()): continue
            if ln.startswith(">"):
                if cur_key is not None: by_c[cur_key[0]].append((cur_key[1], cur_key[2], "".join(chunks)))
                ps = ln[1:].split("|")
                cur_key = (ps[0], int(ps[1]), int(ps[2])) if (len(ps) == 3 and guard.is_dev_chrom("taes_cs", ps[0])) else None
                chunks = []
            elif cur_key is not None:
                chunks.append(ln)
    if cur_key is not None: by_c[cur_key[0]].append((cur_key[1], cur_key[2], "".join(chunks)))
    return {ch: ([t[0] for t in lst], lst) for ch, lst in ((c, sorted(v, key=lambda t: t[0])) for c, v in by_c.items())}


def extract_seq_from_genespace(
    gs_index: Mapping[str, tuple[list[int], list[tuple[int, int, str]]]], chrom: str, center0: int, strand: str, half_win: int
) -> str | None:
    """Extract 5'->3' promoter sequence [-half_win, +half_win] from indexed genespace."""
    if (ent := gs_index.get(chrom)) is None: return None
    starts, ivs = ent; q_lo, q_hi = center0 - half_win, center0 + half_win + 1
    if (idx := bisect.bisect_right(starts, q_lo) - 1) < 0: return None
    s0, e0, seq = ivs[idx]
    if q_lo < s0 or q_hi > e0: return None
    raw = seq[q_lo - s0 : q_hi - s0]
    return raw if strand == "+" else reverse_complement(raw)


def _rbbh_peptide_pair(
    prots_a: Sequence[tuple[str, str]], prots_b: Sequence[tuple[str, str]], *, kmer: int = 7, step: int = 2, min_shared: int = 4, min_margin: int = 2
) -> dict[str, tuple[str, int]]:
    def _idx(prots: Sequence[tuple[str, str]]) -> dict[str, int]:
        km_m: dict[str, list[int]] = defaultdict(list)
        for i, (_, aa) in enumerate(prots):
            seen: set[str] = set()
            for j in range(0, len(aa) - kmer + 1, step):
                km = aa[j : j + kmer]
                if "X" not in km and "*" not in km and km not in seen: seen.add(km); km_m[km].append(i)
        return {km: idxs[0] for km, idxs in km_m.items() if len(idxs) == 1}
    ua, ub = _idx(prots_a), _idx(prots_b)
    ab_v: dict[int, Counter[int]] = defaultdict(Counter); ba_v: dict[int, Counter[int]] = defaultdict(Counter)
    for km, ia in ua.items():
        if (ib := ub.get(km)) is not None: ab_v[ia][ib] += 1; ba_v[ib][ia] += 1
    _top = lambda votes: {ki: (t[0][0], t[0][1]) for ki, cnt in votes.items() if (t := cnt.most_common(2))[0][1] >= min_shared and (len(t) == 1 or t[0][1] - t[1][1] >= min_margin)}
    a2b, b2a = _top(ab_v), _top(ba_v)
    return {prots_a[ia][0]: (prots_b[ib][0], int(sc)) for ia, (ib, sc) in a2b.items() if b2a.get(ib, (-1, 0))[0] == ia}


def identify_dev_1to1to1_triads(
    dev_genes: Sequence[WheatGene], dev_aa: Mapping[str, str], guard: SplitGuard, *, min_aa_len: int = 40, synteny_window: int = 25
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Identify collinear 1:1:1 A:B:D syntenic homeolog triads strictly on DEV Groups 1,2,3,4,7."""
    gmap = {g.gene_id: g for g in dev_genes if guard.is_dev_chrom("taes_cs", g.chrom)}
    by_sub: dict[str, list[tuple[str, str]]] = {"A": [], "B": [], "D": []}
    for g in gmap.values():
        if len(aa := dev_aa.get(g.gene_id, "")) >= min_aa_len and g.group in DEV_HOMOEOLOGOUS_GROUPS:
            by_sub[g.subgenome].append((g.gene_id, aa))
    ab, ad, bd = _rbbh_peptide_pair(by_sub["A"], by_sub["B"]), _rbbh_peptide_pair(by_sub["A"], by_sub["D"]), _rbbh_peptide_pair(by_sub["B"], by_sub["D"])
    by_grp: dict[int, list[Any]] = defaultdict(list); n_raw = 0
    for gid_a, (gid_b, sc_ab) in sorted(ab.items()):
        if gid_a not in ad or gid_b not in bd: continue
        gid_d1, sc_ad = ad[gid_a]; gid_d2, sc_bd = bd[gid_b]
        if gid_d1 != gid_d2: continue
        ga, gb, gd = gmap[gid_a], gmap[gid_b], gmap[gid_d1]
        if ga.group == gb.group == gd.group and ga.group in DEV_HOMOEOLOGOUS_GROUPS:
            by_grp[ga.group].append((ga, gb, gd, sc_ab, sc_ad, sc_bd)); n_raw += 1

    triads: list[dict[str, Any]] = []; per_group_counts: dict[str, int] = {}
    for grp in DEV_HOMOEOLOGOUS_GROUPS:
        lst = sorted(by_grp.get(grp, []), key=lambda x: x[0].rank_on_chrom); kept_grp = 0
        for idx, (ga, gb, gd, sc_ab, sc_ad, sc_bd) in enumerate(lst):
            col_hits = sum(
                1 for j in range(max(0, idx - 6), min(len(lst), idx + 7)) if j != idx
                and abs(lst[j][0].rank_on_chrom - ga.rank_on_chrom) <= synteny_window
                and abs(lst[j][1].rank_on_chrom - gb.rank_on_chrom) <= synteny_window
                and abs(lst[j][2].rank_on_chrom - gd.rank_on_chrom) <= synteny_window
            )
            if col_hits >= 1:
                kept_grp += 1
                triads.append({"triad_id": f"TRIAD_{grp}_{kept_grp:04d}", "group": grp, "gene_id_a": ga.gene_id, "gene_id_b": gb.gene_id, "gene_id_d": gd.gene_id, "chrom_a": ga.chrom, "chrom_b": gb.chrom, "chrom_d": gd.chrom, "strand_a": ga.strand, "strand_b": gb.strand, "strand_d": gd.strand, "sc_ab": sc_ab, "sc_ad": sc_ad, "sc_bd": sc_bd, "collinear_neighbors": col_hits})
        per_group_counts[f"group_{grp}"] = kept_grp
    return triads, {"n_rbbh_ab": len(ab), "n_rbbh_ad": len(ad), "n_rbbh_bd": len(bd), "n_raw_same_group_triads": n_raw, "n_collinear_dev_triads": len(triads), "per_group_counts": per_group_counts, "straddling_vault_groups_5_6_rate": 0.0}


def call_wheat_tss_clusters(
    ctss_by_cs: Mapping[tuple[str, str], Mapping[int, float]], *, genes: Sequence[WheatGene], guard: SplitGuard,
    gs_index: Mapping[str, tuple[list[int], list[tuple[int, int, str]]]] | None = None,
    half_win_seq: int = 550, cluster_half_w: int = 50, min_tags: float = 5.0, max_tx5_up_bp: int = 2000, max_tx5_dn_bp: int = 300,
) -> list[TSSCall]:
    """Chromatin-free greedy +/-50 bp dominant-TSS clustering linked to DEV wheat genes."""
    tmp_pts: dict[tuple[str, str], list[tuple[int, WheatGene]]] = defaultdict(list)
    for g in genes:
        if guard.is_dev_chrom("taes_cs", g.chrom):
            for p5 in g.tx_5p_positions0: tmp_pts[(g.chrom, g.strand)].append((p5, g))
            tmp_pts[(g.chrom, g.strand)].append((g.first_cds_base0, g))
    gene_pts = {cs: ([x[0] for x in lst], lst) for cs, lst in ((k, sorted(v, key=lambda x: x[0])) for k, v in tmp_pts.items())}

    raw_clusters: list[tuple[str, str, int, float, float, float, float]] = []
    for (chrom, strand), pos_map in sorted(ctss_by_cs.items()):
        if not guard.is_dev_chrom("taes_cs", chrom): continue
        rem = {int(p): float(w) for p, w in pos_map.items() if float(w) > 0.0}
        for t_dom in sorted(rem.keys(), key=lambda p: (rem[p], -p if strand == "+" else p), reverse=True):
            if t_dom not in rem: continue
            dom_w = rem[t_dom]
            members = [(p, rem.pop(p)) for p in range(t_dom - cluster_half_w, t_dom + cluster_half_w + 1) if p in rem]
            if (tot_w := float(sum(w for _, w in members))) >= min_tags:
                mean_p, iqr = _weighted_iqr_5p_to_3p(members, strand)
                raw_clusters.append((chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr))

    best_by_gene: dict[str, TSSCall] = {}; pad = max(max_tx5_up_bp, max_tx5_dn_bp) + 50
    for chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr in raw_clusters:
        if (ent := gene_pts.get((chrom, strand))) is None: continue
        coords, lst = ent; best_g, best_d = None, None
        for idx in range(bisect.bisect_left(coords, t_dom - pad), bisect.bisect_right(coords, t_dom + pad)):
            p5, g = lst[idx]; rel = (t_dom - p5) if strand == "+" else (p5 - t_dom)
            if -max_tx5_up_bp <= rel <= max_tx5_dn_bp and (best_d is None or abs(rel) < best_d): best_d, best_g = abs(rel), g
        if best_g is None or guard.is_excluded_locus("taes_cs", chrom, t_dom, locus_id=best_g.gene_id): continue
        pseq = extract_seq_from_genespace(gs_index, chrom, t_dom, strand, half_win_seq) if gs_index is not None else None
        if gs_index is not None and pseq is None: continue
        utr5 = (best_g.first_cds_base0 - t_dom) if strand == "+" else (t_dom - best_g.first_cds_base0)
        call = TSSCall(best_g.gene_id, chrom, strand, t_dom, mean_p, tot_w, dom_w, iqr, int(utr5), cds_intervals_to_relative_half_open(best_g.cds_intervals_0, t_dom, strand), pseq, True)
        if (prev := best_by_gene.get(best_g.gene_id)) is None or call.total_tags > prev.total_tags: best_by_gene[best_g.gene_id] = call
    return sorted(best_by_gene.values(), key=lambda c: (c.chrom, c.tss_pos0, c.strand, c.gene_id))


def _pairwise_align_flank(seq_a: str, seq_b: str, flank: int) -> dict[str, Any] | None:
    anchors = _find_collinear_anchors(seq_a, seq_b, k=11, max_diag_shift=320) or _find_collinear_anchors(seq_a, seq_b, k=9, max_diag_shift=320)
    if len(anchors) < 2: return None
    pa, pb, prev_a, prev_b = [], [], 0, 0
    for ax, bx, ln in anchors:
        ga, gb = _affine_nw_block(seq_a[prev_a:ax], seq_b[prev_b:bx], max_band=45)
        pa.extend((ga, seq_a[ax : ax + ln])); pb.extend((gb, seq_b[bx : bx + ln])); prev_a, prev_b = ax + ln, bx + ln
    ta, tb = _affine_nw_block(seq_a[prev_a:], seq_b[prev_b:], max_band=45)
    aln_a, aln_b = "".join(pa + [ta]), "".join(pb + [tb]); n_cols = len(aln_a)
    a2c, b2c, c2b = {}, {}, np.full(n_cols, -1, dtype=np.int32); ia = ib = 0
    for c in range(n_cols):
        if aln_a[c] != "-": a2c[ia], ia = c, ia + 1
        if aln_b[c] != "-": b2c[ib], c2b[c], ib = c, ib, ib + 1
    if flank not in a2c or flank not in b2c: return None
    c_ta, c_tb = a2c[flank], b2c[flank]; c_mid = (c_ta + c_tb) // 2
    ident = lambda lo, hi: sum(1 for k in range(max(0, lo), min(n_cols, hi)) if aln_a[k] == aln_b[k] != "-") / float(max(1, min(n_cols, hi) - max(0, lo)))
    up_id, dn_id, co_id = ident(c_mid - 950, c_mid - 550), ident(c_mid + 550, c_mid + 950), ident(c_mid - 150, c_mid + 250)
    if max(up_id, dn_id) < 0.50 or co_id < 0.50: return None
    n_ind = sum(1 for k in range(max(0, c_mid - 50), min(n_cols, c_mid + 171)) if aln_a[k] == "-" or aln_b[k] == "-")
    b_at_a = int(c2b[c_ta])
    for d in range(1, 50):
        if b_at_a < 0 and c_ta + d < n_cols and c2b[c_ta + d] >= 0: b_at_a = int(c2b[c_ta + d])
        if b_at_a < 0 and c_ta - d >= 0 and c2b[c_ta - d] >= 0: b_at_a = int(c2b[c_ta - d])
    return None if b_at_a < 0 else {"delta_tss": int(c_tb - c_ta), "b_at_a_flank": b_at_a, "n_indels_core": int(n_ind), "core_id": float(co_id), "ext_id": float(max(up_id, dn_id))}


def _align_triad_worker(task: tuple[Any, ...]) -> tuple[str, dict[str, Any]] | None:
    tid, seq_a, seq_b, seq_d, flank = task
    r_ad, r_ab, r_bd = _pairwise_align_flank(seq_a, seq_d, flank), _pairwise_align_flank(seq_a, seq_b, flank), _pairwise_align_flank(seq_b, seq_d, flank)
    if r_ad is None or r_ab is None or r_bd is None: return None
    if (closure_err := abs((r_ab["delta_tss"] + r_bd["delta_tss"]) - r_ad["delta_tss"])) > 10: return None
    c_mean = int(round((r_ab["delta_tss"] + r_ad["delta_tss"]) / 3.0))
    return tid, {
        "c_tss_a": -c_mean, "c_tss_b": int(r_ab["delta_tss"] - c_mean), "c_tss_d": int(r_ad["delta_tss"] - c_mean),
        "shift_a": c_mean, "shift_b": int((r_ab["b_at_a_flank"] - flank) + c_mean), "shift_d": int((r_ad["b_at_a_flank"] - flank) + c_mean),
        "delta_tss_ad": int(r_ad["delta_tss"]), "delta_tss_ab": int(r_ab["delta_tss"]), "delta_tss_bd": int(r_bd["delta_tss"]),
        "closure_err_bp": int(closure_err), "n_indels_ad": int(r_ad["n_indels_core"]),
        "n_indels_3way_max": int(max(r_ad["n_indels_core"], r_ab["n_indels_core"], r_bd["n_indels_core"])),
        "core_id_min": float(min(r_ad["core_id"], r_ab["core_id"], r_bd["core_id"])),
        "ext_id_min": float(min(r_ad["ext_id"], r_ab["ext_id"], r_bd["ext_id"])),
    }


def _shift_hist(row: np.ndarray, sh: int, w_len: int) -> np.ndarray:
    arr = np.zeros(w_len, dtype=np.float32)
    if abs(sh) < w_len:
        if sh >= 0: arr[: w_len - sh] = row[sh:]
        else: arr[-sh:] = row[: w_len + sh]
    return arr


def build_wheat_frame_h_triads(
    triads: Sequence[Mapping[str, Any]], calls_by_gid: Mapping[str, TSSCall],
    gs_index: Mapping[str, tuple[list[int], list[tuple[int, int, str]]]],
    hists_by_track: Mapping[str, tuple[Mapping[str, int], np.ndarray]], u50_by_gid: Mapping[str, float],
    guard: SplitGuard, *, flank_bp: int = 1100, hist_half_win: int = 500, seq_half_win: int = 550, max_workers: int = 8,
) -> dict[str, Any]:
    """Build Frame-H external flank-anchored 1:1:1 A:B:D DEV triads with rank-2 Helmert tracks."""
    tasks, meta = [], {}
    for tr in triads:
        ca, cb, cd = calls_by_gid.get(tr["gene_id_a"]), calls_by_gid.get(tr["gene_id_b"]), calls_by_gid.get(tr["gene_id_d"])
        if ca is None or cb is None or cd is None: continue
        if not (guard.is_dev_chrom("taes_cs", ca.chrom) and guard.is_dev_chrom("taes_cs", cb.chrom) and guard.is_dev_chrom("taes_cs", cd.chrom)): continue
        sa, sb, sd = extract_seq_from_genespace(gs_index, ca.chrom, ca.tss_pos0, ca.strand, flank_bp), extract_seq_from_genespace(gs_index, cb.chrom, cb.tss_pos0, cb.strand, flank_bp), extract_seq_from_genespace(gs_index, cd.chrom, cd.tss_pos0, cd.strand, flank_bp)
        if sa and sb and sd: meta[tr["triad_id"]] = (tr, ca, cb, cd); tasks.append((tr["triad_id"], sa, sb, sd, flank_bp))

    aligned: list[tuple[str, dict[str, Any]]] = []
    if tasks:
        with ProcessPoolExecutor(max_workers=max_workers) as ex:
            aligned = [r for r in ex.map(_align_triad_worker, tasks, chunksize=16) if r is not None]

    w_len, records, inv2, inv6 = 2 * hist_half_win + 1, [], float(1.0 / np.sqrt(2.0)), float(1.0 / np.sqrt(6.0))
    for tid, res in aligned:
        tr, ca, cb, cd = meta[tid]
        anc_a = ca.tss_pos0 + (res["shift_a"] if ca.strand == "+" else -res["shift_a"])
        anc_b = cb.tss_pos0 + (res["shift_b"] if cb.strand == "+" else -res["shift_b"])
        anc_d = cd.tss_pos0 + (res["shift_d"] if cd.strand == "+" else -res["shift_d"])
        seq_a, seq_b, seq_d = extract_seq_from_genespace(gs_index, ca.chrom, anc_a, ca.strand, seq_half_win), extract_seq_from_genespace(gs_index, cb.chrom, anc_b, cb.strand, seq_half_win), extract_seq_from_genespace(gs_index, cd.chrom, anc_d, cd.strand, seq_half_win)
        if not (seq_a and seq_b and seq_d): continue
        sh_a, sh_b, sh_d = float(res["shift_a"]), float(res["shift_b"]), float(res["shift_d"])
        holes = build_promoter_holes_half_open(
            tss_rel_offsets_bp=(float(res["c_tss_a"]), float(res["c_tss_b"]), float(res["c_tss_d"])),
            cds_intervals_rel_bp=[(lo - sh_a, hi - sh_a) for lo, hi in ca.cds_intervals_rel_bp] + [(lo - sh_b, hi - sh_b) for lo, hi in cb.cds_intervals_rel_bp] + [(lo - sh_d, hi - sh_d) for lo, hi in cd.cds_intervals_rel_bp],
        )
        proj: dict[str, dict[str, np.ndarray]] = {}
        for tk, (id2r, mat) in hists_by_track.items():
            ha, hb, hd = _shift_hist(mat[id2r[ca.gene_id]], res["shift_a"], w_len), _shift_hist(mat[id2r[cb.gene_id]], res["shift_b"], w_len), _shift_hist(mat[id2r[cd.gene_id]], res["shift_d"], w_len)
            proj[tk] = {"a": ha, "b": hb, "d": hd, "diff_ad": ha - hd, "diff_ab": ha - hb, "diff_bd": hb - hd, "helmert_u1": (ha - hd) * inv2, "helmert_u2": (ha + hd - 2.0 * hb) * inv6}
        u50_a, u50_b, u50_d = float(u50_by_gid.get(ca.gene_id, 0.0)), float(u50_by_gid.get(cb.gene_id, 0.0)), float(u50_by_gid.get(cd.gene_id, 0.0))
        records.append({
            "triad_id": tid, "group": int(tr["group"]), "gene_id_a": ca.gene_id, "gene_id_b": cb.gene_id, "gene_id_d": cd.gene_id,
            "chrom_a": ca.chrom, "chrom_b": cb.chrom, "chrom_d": cd.chrom, "strand_a": ca.strand, "strand_b": cb.strand, "strand_d": cd.strand,
            "anc_pos0_a": int(anc_a), "anc_pos0_b": int(anc_b), "anc_pos0_d": int(anc_d),
            "c_tss_a": res["c_tss_a"], "c_tss_b": res["c_tss_b"], "c_tss_d": res["c_tss_d"],
            "delta_tss_ad": res["delta_tss_ad"], "delta_tss_ab": res["delta_tss_ab"], "delta_tss_bd": res["delta_tss_bd"],
            "n_indels_ad": res["n_indels_ad"], "n_indels_3way_max": res["n_indels_3way_max"],
            "is_s_indel0": bool(res["n_indels_3way_max"] == 0), "is_s_indel0_ad": bool(res["n_indels_ad"] == 0),
            "is_s_indel_small": bool(res["n_indels_3way_max"] <= 5),
            "is_h1_stable_tss": bool(max(abs(res["delta_tss_ad"]), abs(res["delta_tss_ab"]), abs(res["delta_tss_bd"])) <= 3),
            "core_id_min": res["core_id_min"], "ext_id_min": res["ext_id_min"],
            "u50_frac_a": u50_a, "u50_frac_b": u50_b, "u50_frac_d": u50_d, "u50_min_triad": min(u50_a, u50_b, u50_d),
            "block_id_100kb": f"grp{tr['group']}:{anc_a // 100000}", "seq_a": seq_a, "seq_b": seq_b, "seq_d": seq_d,
            "union_holes_json": json.dumps([[float(lo), float(hi)] for lo, hi in holes]), "proj": proj,
        })

    n = len(records)
    stats = {
        "n_collinear_triads_total": len(triads), "n_all3_active_cage": len(tasks), "n_frame_h_aligned": n,
        "n_s_indel0_3way": int(sum(r["is_s_indel0"] for r in records)), "n_s_indel0_ad": int(sum(r["is_s_indel0_ad"] for r in records)),
        "n_s_indel_small_3way": int(sum(r["is_s_indel_small"] for r in records)), "n_h1_stable_tss_3way": int(sum(r["is_h1_stable_tss"] for r in records)),
        "n_u50_ge_080": int(sum(r["u50_min_triad"] >= 0.80 for r in records)),
        "median_core_id_min": float(np.median([r["core_id_min"] for r in records])) if n else float("nan"),
        "median_abs_delta_tss_ad": float(np.median([abs(r["delta_tss_ad"]) for r in records])) if n else float("nan"),
    }
    schema = (
        ("triad_id", str), ("group", np.int32), ("gene_id_a", str), ("gene_id_b", str), ("gene_id_d", str),
        ("chrom_a", str), ("chrom_b", str), ("chrom_d", str), ("strand_a", str), ("strand_b", str), ("strand_d", str),
        ("anc_pos0_a", np.int64), ("anc_pos0_b", np.int64), ("anc_pos0_d", np.int64),
        ("c_tss_a", np.int32), ("c_tss_b", np.int32), ("c_tss_d", np.int32),
        ("delta_tss_ad", np.int32), ("delta_tss_ab", np.int32), ("delta_tss_bd", np.int32),
        ("n_indels_ad", np.int32), ("n_indels_3way_max", np.int32),
        ("is_s_indel0", bool), ("is_s_indel0_ad", bool), ("is_s_indel_small", bool), ("is_h1_stable_tss", bool),
        ("core_id_min", np.float32), ("ext_id_min", np.float32),
        ("u50_frac_a", np.float32), ("u50_frac_b", np.float32), ("u50_frac_d", np.float32), ("u50_min_triad", np.float32),
        ("block_id_100kb", str), ("seq_a", str), ("seq_b", str), ("seq_d", str), ("union_holes_json", str),
    )
    packed: dict[str, Any] = {"stats": stats, "offsets_bp": np.arange(-hist_half_win, hist_half_win + 1, dtype=np.int32), **{k: np.array([r[k] for r in records], dtype=dt) for k, dt in schema}}
    for tk in hists_by_track:
        for suf in ("a", "b", "d", "diff_ad", "diff_ab", "diff_bd", "helmert_u1", "helmert_u2"):
            packed[f"{tk}_{suf}"] = np.stack([r["proj"][tk][suf] for r in records]) if n else np.zeros((0, w_len), dtype=np.float32)
    return packed
