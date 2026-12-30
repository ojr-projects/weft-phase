#!/usr/bin/env python3
"""Phase 2 Single-Shot Confirmatory Runner — Unified `weft_phase v1.1.0` on `VAULT_FINAL`.

Pre-registered in `docs/AUDIT4_V2_KTWINS_PREREGISTRATION.md` BEFORE execution.
Evaluates ONLY `VAULT_FINAL` chromosomes (`chr2, chr8, chr10, chr16, chr20`) using
the upgraded `weft_phase v1.1.0` package (`1:8` K-twins, `[200, 1500]` sparse/CpG
fallback, `proj_gls_batch`, uncapped `max_events=None`, equal event weights),
plus physical `A2` GSE296340 interphase dyad overlays for promoted Track 1 and cfDNA
Midpoint arms.

Preserves all historical `v1.0.0` outputs (`results/audit3_vault_*.json`) untouched.
Writes:
  - results/v2_vault_final_ktwins.json
  - results/logs/v2_vault_final_run.log
"""
from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import sys
import time
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

import weft_phase
from weft_phase.analysis import run_dyad_overlay, run_mapfree_scan
from weft_phase.dsp import BASE_LUT, greedy_thin_positions

DATA_DIR = REPO_ROOT / "data"
T2_DIR = DATA_DIR / "tracks" / "track2_integrations"
T4_DIR = DATA_DIR / "tracks" / "track4"
STAGED_DIR = DATA_DIR / "staged"
GERMLINE_DIR = Path("/home/oliver/code/WEFT/data/germline")
CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/v2_vault_cache")
TABIX_BIN = "/home/oliver/micromamba/envs/modtools/bin/tabix"

OUT_JSON = REPO_ROOT / "results" / "v2_vault_final_ktwins.json"
LOG_PATH = REPO_ROOT / "results" / "logs" / "v2_vault_final_run.log"

VAULT_CHROMS = ("chr2", "chr8", "chr10", "chr16", "chr20")
VAULT_SET = set(VAULT_CHROMS)

VAULT_CFDNA_REGIONS = [
    ("chr2", "20000000-40000000"),
    ("chr8", "20000000-40000000"),
    ("chr10", "20000000-40000000"),
    ("chr16", "10000000-30000000"),
    ("chr20", "35000000-55000000"),
]

CFDNA_DONORS = [
    ("cfDNA_IH02", "EE86275", "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86275/hg38/EE86275.hg38.frag.tsv.bgz", 6201),
    ("cfDNA_IH01", "EE86274", "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86274/hg38/EE86274.hg38.frag.tsv.bgz", 6211),
    ("cfDNA_BH01", "EE86217", "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86217/hg38/EE86217.hg38.frag.tsv.bgz", 6221),
]

COMP = str.maketrans("ACGTacgt", "TGCAtgca")
SINGLE_SIGS = {
    "SBS7a", "SBS7c", "SBS7d", "SBS4", "SBS22", "SBS17b", "SBS17a",
    "SBS18", "SBS1", "SBS2", "SBS13", "SBS9", "SBS5", "SBS40", "SBS3", "SBS12",
}
MMRD_SIGS = ("SBS6", "SBS15", "SBS21", "SBS26", "SBS44")
T1_ALL_ARMS = [
    "SBS7a", "SBS7d", "SBS7c", "SBS17a", "SBS17b", "SBS1",
    "SBS5", "SBS40", "SBS18", "SBS4_LungNonPCAWG", "SBS12", "SBS4_LiverICGC",
    "SBS2", "SBS13",
]


class _Tee:
    def __init__(self, orig, fh):
        self.orig = orig
        self.fh = fh

    def write(self, s: str) -> int:
        self.orig.write(s)
        self.fh.write(s)
        self.fh.flush()
        return len(s)

    def flush(self) -> None:
        self.orig.flush()
        self.fh.flush()


def load_hg38_vault_and_masks() -> tuple[dict[str, str], dict[str, np.ndarray]]:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    seqs: dict[str, str] = {}
    lens: dict[str, int] = {}
    cur = None
    keep_cur = False
    buf: list[str] = []
    fa_p = DATA_DIR / "shared" / "hg38.fa.gz"
    if not fa_p.exists():
        fa_p = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
    with gzip.open(fa_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    seqs[cur] = "".join(buf)
                    lens[cur] = len(seqs[cur])
                cur = line[1:].split()[0]
                buf = []
                keep_cur = (cur in VAULT_SET)
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
            lens[cur] = len(seqs[cur])

    mask_cache = CACHE_DIR / "hg38_vault_masks.npz"
    if mask_cache.exists():
        z = np.load(mask_cache)
        return seqs, {c: z[f"win_{c}"] for c in VAULT_CHROMS}

    base_ok = {c: np.zeros(lens[c], dtype=np.bool_) for c in VAULT_CHROMS}
    with gzip.open(DATA_DIR / "ref" / "hg38_k50.umap.bed.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3 or p[0] not in VAULT_SET:
                continue
            c = p[0]
            base_ok[c][max(0, int(p[1])) : min(lens[c], int(p[2]))] = True

    for c in VAULT_CHROMS:
        b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        base_ok[c] &= (b < 4)

    rmsk_p = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk_p.exists():
        rmsk_p = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
    with gzip.open(rmsk_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8 or p[5] not in VAULT_SET:
                continue
            c = p[5]
            base_ok[c][max(0, int(p[6])) : min(lens[c], int(p[7]))] = False

    trf_p = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    with gzip.open(trf_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 4 or p[1] not in VAULT_SET:
                continue
            c = p[1]
            base_ok[c][max(0, int(p[2])) : min(lens[c], int(p[3]))] = False

    win_ok: dict[str, np.ndarray] = {}
    save_d: dict[str, np.ndarray] = {}
    for c in VAULT_CHROMS:
        ok = base_ok[c]
        n = ok.size
        cs = np.concatenate(([0], np.cumsum(~ok, dtype=np.int32)))
        w = np.zeros(n, dtype=np.bool_)
        w[73 : n - 74] = (cs[147 : n] - cs[0 : n - 147]) == 0
        win_ok[c] = w
        save_d[f"win_{c}"] = w
    np.savez_compressed(mask_cache, **save_d)
    print(f"  [hg38 VAULT_FINAL] Loaded & cached masks in {time.time() - t0:.1f}s", flush=True)
    return seqs, win_ok


def load_hg19_vault() -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur = None
    keep_cur = False
    buf: list[str] = []
    with gzip.open(DATA_DIR / "shared" / "pcawg" / "hg19.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
                keep_cur = (cur in VAULT_SET)
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
    return seqs


class FastChainLiftOverVault:
    def __init__(self, chain_gz: Path):
        blocks_by_c: dict[str, list[tuple[int, int, str, int, int, int]]] = defaultdict(list)
        with gzip.open(chain_gz, "rt", encoding="ascii", errors="ignore") as fh:
            cur_score = 0
            t_name = q_name = ""
            t_pos = q_pos = q_size = 0
            q_strand = 1
            keep_chain = False
            for line in fh:
                if line.startswith("chain "):
                    p = line.split()
                    cur_score = int(p[1])
                    t_name, q_name = p[2], p[7]
                    if t_name not in VAULT_SET or q_name not in VAULT_SET:
                        keep_chain = False
                        continue
                    t_pos = int(p[5])
                    q_size = int(p[8])
                    q_strand = 1 if p[9] == "+" else -1
                    q_pos = int(p[10])
                    keep_chain = True
                elif keep_chain:
                    s = line.strip()
                    if not s:
                        keep_chain = False
                        continue
                    p = s.split()
                    size = int(p[0])
                    if size > 0:
                        q_start = q_pos if q_strand == 1 else (q_size - q_pos - 1)
                        blocks_by_c[t_name].append((t_pos, t_pos + size, q_name, q_start, q_strand, cur_score))
                    if len(p) == 3:
                        t_pos += size + int(p[1])
                        q_pos += size + int(p[2])
                    else:
                        keep_chain = False

        self.chrom_list = sorted(VAULT_CHROMS)
        self.c_to_i = {c: i for i, c in enumerate(self.chrom_list)}
        self.starts: dict[str, np.ndarray] = {}
        self.ends: dict[str, np.ndarray] = {}
        self.q_starts: dict[str, np.ndarray] = {}
        self.q_strands: dict[str, np.ndarray] = {}
        self.q_cidx: dict[str, np.ndarray] = {}
        for c in self.chrom_list:
            blks = blocks_by_c.get(c, [])
            blks.sort(key=lambda x: (-x[5], x[0]))
            acc_s, acc_e, acc_m = [], [], []
            for ts, te, qn, qs, qst, _ in blks:
                pos = bisect.bisect_right(acc_s, ts)
                if pos > 0 and acc_e[pos - 1] > ts:
                    continue
                if pos < len(acc_s) and acc_s[pos] < te:
                    continue
                acc_s.insert(pos, ts)
                acc_e.insert(pos, te)
                acc_m.insert(pos, (self.c_to_i[qn], qs, qst))
            self.starts[c] = np.array(acc_s, dtype=np.int64)
            self.ends[c] = np.array(acc_e, dtype=np.int64)
            if acc_m:
                m_arr = np.array(acc_m, dtype=np.int64)
                self.q_cidx[c] = m_arr[:, 0]
                self.q_starts[c] = m_arr[:, 1]
                self.q_strands[c] = m_arr[:, 2]
            else:
                e0 = np.empty(0, dtype=np.int64)
                self.q_cidx[c], self.q_starts[c], self.q_strands[c] = e0, e0, e0

    def lift_batch(self, chrom: str, pos_arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        starts = self.starts.get(chrom)
        if starts is None or starts.size == 0 or pos_arr.size == 0:
            n = pos_arr.size
            return np.zeros(n, dtype=bool), np.zeros(n, dtype=np.int64), np.zeros(n, dtype=np.int64)
        ends = self.ends[chrom]
        idx = np.searchsorted(starts, pos_arr, side="right") - 1
        in_rng = idx >= 0
        idx_c = np.clip(idx, 0, starts.size - 1)
        ok = in_rng & (pos_arr >= starts[idx_c]) & (pos_arr < ends[idx_c])
        q_ci = self.q_cidx[chrom][idx_c]
        q_pos = self.q_starts[chrom][idx_c] + self.q_strands[chrom][idx_c] * (pos_arr - starts[idx_c])
        return ok, q_ci, q_pos


def _canon_mut_key(tri: str, ref: str, alt: str) -> tuple[str, str] | None:
    tri, ref, alt = tri.upper(), ref.upper(), alt.upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri) or ref not in "ACGT" or alt not in "ACGT" or ref == alt or tri[1] != ref:
        return None
    if ref in ("C", "T"):
        return f"{ref}>{alt}", tri
    return f"{ref.translate(COMP)}>{alt.translate(COMP)}", tri.translate(COMP)[::-1]


def _build_signature_lookups():
    aliquot_to_sp: dict[str, str] = {}
    sp_to_proj: dict[str, str] = {}
    pcawg_all_ids: set[str] = set()
    with open(DATA_DIR / "shared" / "pcawg" / "pcawg_sample_sheet.tsv", "r") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aliquot_to_sp[row["aliquot_id"]] = row["icgc_specimen_id"]
            sp_to_proj[row["icgc_specimen_id"]] = row.get("dcc_project_code", "?")
            for v in row.values():
                if v:
                    pcawg_all_ids.add(v.strip())

    pcawg_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    with open(DATA_DIR / "shared" / "pcawg" / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        header = next(r)
        sigs = header[4:]
        for row in r:
            sp = row[0]
            pcawg_all_ids.add(sp)
            vals = np.array([float(x) for x in row[4:]], dtype=np.float64)
            best_i = int(np.argmax(vals))
            best_s = sigs[best_i]
            best_p = float(vals[best_i])
            if best_p >= 0.70:
                if best_s == "SBS4":
                    if sp_to_proj.get(sp, "").startswith("LI") or sp_to_proj.get(sp, "") == "LIRI-JP":
                        pcawg_lut[(sp, row[2], row[3])] = ("SBS4_LiverICGC",)
                elif best_s in SINGLE_SIGS:
                    pcawg_lut[(sp, row[2], row[3])] = (best_s,)

    with open(DATA_DIR / "shared" / "nonpcawg" / "sigProfiler_SBS_signatures_2019_05_22.csv", "r", newline="") as fh:
        r = csv.reader(fh)
        h_sig = next(r)
        mat_sigs = h_sig[2:]
        W_dict = {(row[0], row[1]): np.array([float(x) for x in row[2:]], dtype=np.float64) for row in r}

    nonp_lut: dict[tuple[str, str, str], tuple[str, ...]] = {}
    with open(DATA_DIR / "shared" / "nonpcawg" / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv", "r", newline="") as fh:
        r = csv.DictReader(fh)
        common_sigs = [s for s in mat_sigs if s in (r.fieldnames or [])]
        mat_idx = [mat_sigs.index(s) for s in common_sigs]
        W_sub = {k: v[mat_idx] for k, v in W_dict.items()}
        for row in r:
            samp = row["Sample Names"]
            if samp in pcawg_all_ids:
                continue
            ct = row.get("Cancer Types", "")
            e = np.array([float(row[s]) for s in common_sigs], dtype=np.float64)
            if e.sum() <= 0:
                continue
            for ctx_key, w_vec in W_sub.items():
                num = e * w_vec
                tot = float(num.sum())
                if tot <= 0.0:
                    continue
                probs = num / tot
                best_i = int(np.argmax(probs))
                best_s = common_sigs[best_i]
                best_p = float(probs[best_i])
                if best_p >= 0.70:
                    if best_s == "SBS4":
                        if "Lung" in ct:
                            nonp_lut[(samp, ctx_key[0], ctx_key[1])] = ("SBS4_LungNonPCAWG",)
                    elif best_s in SINGLE_SIGS:
                        nonp_lut[(samp, ctx_key[0], ctx_key[1])] = (best_s,)
    return pcawg_lut, nonp_lut, aliquot_to_sp


def load_track1_vault(hg38_v: dict[str, str], win_ok: dict[str, np.ndarray], fast_lo: FastChainLiftOverVault) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    cache_path = CACHE_DIR / "track1_vault_win147.npz"
    if cache_path.exists():
        z = np.load(cache_path)
        return {a: ({c: z[f"{a}__{c}__p"] for c in VAULT_CHROMS}, {c: z[f"{a}__{c}__d"] for c in VAULT_CHROMS}) for a in T1_ALL_ARMS}

    t0 = time.time()
    print("  [Track 1 VAULT_FINAL] Parsing PCAWG + nonPCAWG & lifting...", flush=True)
    hg19_v = load_hg19_vault()
    pcawg_lut, nonp_lut, aliquot_to_sp = _build_signature_lookups()
    c_list = fast_lo.chrom_list
    raw_by_arm_c: dict[str, dict[str, list[tuple[int, int, str]]]] = {a: {c: [] for c in c_list} for a in T1_ALL_ARMS}
    donor_id_map: dict[str, int] = {}

    def _did(d: str) -> int:
        i = donor_id_map.get(d)
        if i is None:
            i = len(donor_id_map)
            donor_id_map[d] = i
        return i

    maf_gz = DATA_DIR / "shared" / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    with gzip.open(maf_gz, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ic, ip, ivt = hdr.index("Chromosome"), hdr.index("Start_position"), hdr.index("Variant_Type")
        ir, ia, it, iref = hdr.index("Reference_Allele"), hdr.index("Tumor_Seq_Allele2"), hdr.index("Tumor_Sample_Barcode"), hdr.index("ref_context")
        for line in fh:
            p = line.split("\t")
            c = p[ic] if p[ic].startswith("chr") else ("chr" + p[ic])
            if c not in VAULT_SET or p[ivt] != "SNP":
                continue
            sp = aliquot_to_sp.get(p[it])
            if sp is None:
                continue
            ctx = p[iref]
            if len(ctx) < 12:
                continue
            key = _canon_mut_key(ctx[9:12], p[ir], p[ia])
            if key is None:
                continue
            arms = pcawg_lut.get((sp, key[0], key[1]))
            if arms is None:
                continue
            pos0 = int(p[ip]) - 1
            did = _did("P:" + sp)
            rb = p[ir].upper()
            for a in arms:
                if a in raw_by_arm_c:
                    raw_by_arm_c[a][c].append((pos0, did, rb))

    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if c not in VAULT_SET or p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            pos0 = int(p[6]) - 1
            s19 = hg19_v[c]
            if pos0 < 1 or pos0 >= len(s19) - 1:
                continue
            key = _canon_mut_key(s19[pos0 - 1 : pos0 + 2], p[8], p[9])
            if key is None:
                continue
            arms = nonp_lut.get((p[1], key[0], key[1]))
            if arms is None:
                continue
            did = _did("N:" + p[1])
            rb = p[8].upper()
            for a in arms:
                if a in raw_by_arm_c:
                    raw_by_arm_c[a][c].append((pos0, did, rb))

    out: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {}
    save_d: dict[str, np.ndarray] = {}
    for a in T1_ALL_ARMS:
        by_c_lists = {c: ([], []) for c in c_list}
        for c in c_list:
            recs = raw_by_arm_c[a][c]
            if not recs:
                continue
            pos19 = np.fromiter((r[0] for r in recs), dtype=np.int64, count=len(recs))
            dids = np.fromiter((r[1] for r in recs), dtype=np.int32, count=len(recs))
            rbs = np.fromiter((ord(r[2]) for r in recs), dtype=np.uint8, count=len(recs))
            ok, q_ci, q_pos = fast_lo.lift_batch(c, pos19)
            if not np.any(ok):
                continue
            q_ci, q_pos, dids, rbs = q_ci[ok], q_pos[ok], dids[ok], rbs[ok]
            for ti, tc in enumerate(c_list):
                mt = q_ci == ti
                if not np.any(mt):
                    continue
                tp, td, tr = q_pos[mt], dids[mt], rbs[mt]
                s38 = hg38_v[tc]
                inb = (tp >= 80) & (tp < len(s38) - 80)
                tp, td, tr = tp[inb], td[inb], tr[inb]
                if tp.size == 0:
                    continue
                vm = win_ok[tc][tp]
                tp, td, tr = tp[vm], td[vm], tr[vm]
                if tp.size == 0:
                    continue
                ref_ok = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)[tp] == tr
                tp, td = tp[ref_ok], td[ref_ok]
                if tp.size:
                    by_c_lists[tc][0].append(tp)
                    by_c_lists[tc][1].append(td)

        p_d, d_d = {}, {}
        for tc in c_list:
            if not by_c_lists[tc][0]:
                p_d[tc] = np.empty(0, dtype=np.int64)
                d_d[tc] = np.empty(0, dtype=np.int32)
            else:
                tp = np.concatenate(by_c_lists[tc][0])
                td = np.concatenate(by_c_lists[tc][1])
                order = np.lexsort((tp, td))
                tp, td = tp[order], td[order]
                keep = np.zeros(tp.size, dtype=np.bool_)
                last_d = -1
                last_p = -10**9
                for ik in range(tp.size):
                    dc, pc = int(td[ik]), int(tp[ik])
                    if dc != last_d or (pc - last_p) >= 200:
                        keep[ik] = True
                        last_d = dc
                        last_p = pc
                tp, td = tp[keep], td[keep]
                po = np.argsort(tp)
                p_d[tc], d_d[tc] = tp[po], td[po]
            save_d[f"{a}__{tc}__p"] = p_d[tc]
            save_d[f"{a}__{tc}__d"] = d_d[tc]
        out[a] = (p_d, d_d)
    np.savez_compressed(cache_path, **save_d)
    print(f"  [Track 1 VAULT_FINAL] Cached {len(T1_ALL_ARMS)} arms in {time.time() - t0:.1f}s", flush=True)
    return out


def load_bed_vault(files: list[Path], shift_start: int, build: str, fast_lo: FastChainLiftOverVault | None) -> dict[str, np.ndarray]:
    """Load BED coordinates for VAULT_FINAL with the exact AUDIT3/DEV/VAL_DEV read-density stride."""
    raw: dict[str, set[int]] = {c: set() for c in VAULT_CHROMS}
    for fp in files:
        sz_mb = fp.stat().st_size / 1e6
        stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
        seen_c: dict[str, int] = defaultdict(int)
        op = gzip.open if fp.suffix == ".gz" else open
        with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.split("\t", 4)
                if len(p) < 3 or p[0] not in VAULT_SET:
                    continue
                c = p[0]
                seen_c[c] += 1
                if stride > 1 and (seen_c[c] % stride) != 0:
                    continue
                raw[c].add(int(p[1]) + shift_start)

    if build == "hg38":
        return {c: np.array(sorted(raw[c]), dtype=np.int64) for c in VAULT_CHROMS}
    assert fast_lo is not None
    out: dict[str, list[np.ndarray]] = {c: [] for c in VAULT_CHROMS}
    for c in VAULT_CHROMS:
        arr = np.array(sorted(raw[c]), dtype=np.int64)
        if arr.size == 0:
            continue
        ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
        if not np.any(ok):
            continue
        q_ci, q_pos = q_ci[ok], q_pos[ok]
        for ti, tc in enumerate(fast_lo.chrom_list):
            m = q_ci == ti
            if np.any(m):
                out[tc].append(q_pos[m])
    return {c: (np.unique(np.concatenate(out[c])) if out[c] else np.empty(0, dtype=np.int64)) for c in VAULT_CHROMS}


def _stream_cfdna_region_full(args: tuple[str, str, str, str]) -> tuple[str, np.ndarray, np.ndarray]:
    bgz_url, chrom, rng_s, tbi_dir = args
    import subprocess
    proc = subprocess.Popen([TABIX_BIN, bgz_url, f"{chrom}:{rng_s}"], stdout=subprocess.PIPE, text=True, cwd=tbi_dir)
    assert proc.stdout is not None
    s_list: list[int] = []
    m_list: list[int] = []
    for line in proc.stdout:
        p = line.split("\t")
        if p[0] != chrom or int(p[3]) < 30:
            continue
        s, e = int(p[1]), int(p[2])
        flen = e - s
        if 100 <= flen <= 150:
            s_list.append(s if p[4].strip() == "+" else (e - 1))
        elif 160 <= flen <= 175:
            m_list.append((s + e) // 2)
    rc = proc.wait()
    if rc != 0:
        raise RuntimeError(f"tabix failed (rc={rc}) for {chrom}:{rng_s} {bgz_url}")
    return chrom, np.array(s_list, dtype=np.int64), np.array(m_list, dtype=np.int64)


def load_cfdna_donor_vault(eid: str, bgz_url: str) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    cache_path = CACHE_DIR / f"cfdna_{eid}_vault_full.npz"
    if cache_path.exists():
        z = np.load(cache_path)
        return ({c: z[f"short_{c}"] for c in VAULT_CHROMS}, {c: z[f"mono_{c}"] for c in VAULT_CHROMS})

    tbi_dir = CACHE_DIR / "tbi_tmp" / eid
    tbi_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    short_d: dict[str, np.ndarray] = {}
    mono_d: dict[str, np.ndarray] = {}
    # Pre-warm index cleanly before spawning parallel region workers
    _stream_cfdna_region_full((bgz_url, VAULT_CFDNA_REGIONS[0][0], VAULT_CFDNA_REGIONS[0][1], str(tbi_dir)))
    with ThreadPoolExecutor(max_workers=5) as ex:
        for c, s_arr, m_arr in ex.map(
            _stream_cfdna_region_full,
            [(bgz_url, c, r, str(tbi_dir)) for c, r in VAULT_CFDNA_REGIONS],
        ):
            short_d[c] = np.unique(s_arr)
            mono_d[c] = np.unique(m_arr)

    save_d = {}
    for c in VAULT_CHROMS:
        save_d[f"short_{c}"] = short_d[c]
        save_d[f"mono_{c}"] = mono_d[c]
    np.savez_compressed(cache_path, **save_d)
    print(f"  [cfDNA {eid} VAULT_FINAL] Cached in {time.time() - t0:.1f}s (short={sum(v.size for v in short_d.values()):,}, mono={sum(v.size for v in mono_d.values()):,})", flush=True)
    return short_d, mono_d


def load_1000g_chr20_vault(hg38_v: dict[str, str]) -> dict[str, dict[str, np.ndarray]]:
    cache_path = CACHE_DIR / "germline_1000g_chr20_vault.npz"
    buckets = ("AC1_nonCpG", "AC1_CpG", "Rare_AC2_5_nonCpG", "Rare_AC2_5_CpG", "Common_AF5pct_nonCpG", "Common_AF5pct_CpG")
    if cache_path.exists():
        z = np.load(cache_path)
        return {b: {c: (z[b] if c == "chr20" else np.empty(0, dtype=np.int64)) for c in VAULT_CHROMS} for b in buckets}

    vcf_p = GERMLINE_DIR / "1000g_30x_chr20.annotated.vcf.gz"
    raw: dict[str, list[int]] = {b: [] for b in buckets}
    s20 = hg38_v["chr20"]
    L20 = len(s20)
    t0 = time.time()
    print(f"  [1000G chr20 VAULT_FINAL] Streaming {vcf_p.name}...", flush=True)
    with gzip.open(vcf_p, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
            if c != "chr20" or p[6] not in ("PASS", "."):
                continue
            ref, alt = p[3], p[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            ac, af = -1, -1.0
            for tok in p[7].split(";", 4):
                if tok.startswith("AC="):
                    try:
                        ac = int(tok[3:])
                    except ValueError:
                        pass
                elif tok.startswith("AF="):
                    try:
                        af = float(tok[3:])
                    except ValueError:
                        pass
            if ac == 1:
                tier = "AC1"
            elif 2 <= ac <= 5:
                tier = "Rare_AC2_5"
            elif af >= 0.05:
                tier = "Common_AF5pct"
            else:
                continue
            pos0 = int(p[1]) - 1
            if pos0 < 80 or pos0 >= L20 - 80:
                continue
            is_cpg = (ref == "C" and alt == "T" and s20[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s20[pos0 - 1] == "C")
            raw[f"{tier}_{'CpG' if is_cpg else 'nonCpG'}"].append(pos0)

    save_d = {b: np.unique(np.array(raw[b], dtype=np.int64)) for b in buckets}
    np.savez_compressed(cache_path, **save_d)
    print(f"  [1000G chr20 VAULT_FINAL] Cached in {time.time() - t0:.1f}s", flush=True)
    return {b: {c: (save_d[b] if c == "chr20" else np.empty(0, dtype=np.int64)) for c in VAULT_CHROMS} for b in buckets}


def load_vault_dyads() -> dict[str, np.ndarray]:
    dy_p = STAGED_DIR / "human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz"
    raw: dict[str, list[int]] = {c: [] for c in VAULT_CHROMS}
    with gzip.open(dy_p, "rt", encoding="ascii", errors="ignore") as fh:
        hdr = fh.readline()
        for line in fh:
            p = line.split("\t", 2)
            if len(p) >= 2 and p[0] in VAULT_SET:
                raw[p[0]].append(int(p[1]))
    return {c: np.unique(np.array(raw[c], dtype=np.int64)) for c in VAULT_CHROMS}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--confirm-vault-unseal", action="store_true", help="Required explicit unseal flag matching AUDIT4 preregistration")
    ap.add_argument("--update-uv-gse119249", action="store_true", help="Patch ONLY UV_CPD_Cellular_vs_Naked (GSE119249 hg19->hg38 liftOver fix) inside existing OUT_JSON")
    args = ap.parse_args()
    if not args.confirm_vault_unseal:
        print("REFUSED: must pass --confirm-vault-unseal (see docs/AUDIT4_V2_KTWINS_PREREGISTRATION.md)", file=sys.stderr)
        raise SystemExit(2)

    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    log_mode = "a" if args.update_uv_gse119249 else "w"
    log_fh = LOG_PATH.open(log_mode, encoding="utf-8")
    sys.stdout = _Tee(sys.__stdout__, log_fh)
    try:
        if args.update_uv_gse119249:
            _update_uv_gse119249(time.time())
        else:
            _run_all(time.time())
    finally:
        sys.stdout = sys.__stdout__
        log_fh.close()


def _update_uv_gse119249(t0: float) -> None:
    if not OUT_JSON.exists():
        raise FileNotFoundError(f"Missing existing OUT_JSON for surgical UV update: {OUT_JSON}")
    results = json.loads(OUT_JSON.read_text(encoding="utf-8"))
    print(f"\n=== Surgical GSE119249 hg19->hg38 LiftOver Update (weft_phase v{weft_phase.__version__}) ===", flush=True)
    hg38_v, win_ok = load_hg38_vault_and_masks()
    fast_lo = FastChainLiftOverVault(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz")
    uv_cell = load_bed_vault([T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz"], 0, "hg19", fast_lo)
    uv_nak = load_bed_vault([T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz"], 0, "hg19", fast_lo)
    res_uv = run_mapfree_scan(hg38_v, uv_cell, win_ok, mask_radius=6, is_half=True, thin_bp=200, max_events=None, k_twins=8, naked_events_by_c=uv_nak, seed=6001)
    res_uv["track"] = 4
    res_uv["group"] = "Tier1_Primary"
    results["arms"]["UV_CPD_Cellular_vs_Naked"] = res_uv
    r_uc, r_un, pr_u = res_uv["A1"]["rank12"], res_uv["naked_A1"]["rank12"], res_uv["paired_cell_vs_naked_A1"]
    print(f"  VF T4 UV_CPD_Cell  n={res_uv['A1']['n_a1_pairs']:7d} Keff={res_uv['A1']['K_eff_mean']:4.2f} | phi={r_uc['phi_pred_deg']:+6.1f} R={r_uc['R_nb']:5.2f} z={r_uc['snr_z_f0']:5.2f} p={r_uc['p_FWER']:.4f}", flush=True)
    print(f"  VF T4 UV_CPD_Naked n={res_uv['naked_A1']['n_a1_pairs']:7d} Keff={res_uv['naked_A1']['K_eff_mean']:4.2f} | phi={r_un['phi_pred_deg']:+6.1f} R={r_un['R_nb']:5.2f} z={r_un['snr_z_f0']:5.2f} p={r_un['p_FWER']:.4f} | swap diff={pr_u['amp_diff_cell_minus_naked']:+.4f} CI={pr_u['amp_diff_boot95_ci']} p={pr_u['p_swap']:.4f}", flush=True)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"Updated {OUT_JSON} in {time.time() - t0:.1f}s", flush=True)


def _run_all(t0: float) -> None:

    print(f"=== Phase 2 Single-Shot VAULT_FINAL v2 Confirmatory Run (weft_phase v{weft_phase.__version__}) ===", flush=True)
    hg38_v, win_ok = load_hg38_vault_and_masks()
    fast_lo = FastChainLiftOverVault(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz")
    dyads_v = load_vault_dyads()
    print(f"  Staged GSE296340 VAULT_FINAL interphase dyads: {sum(v.size for v in dyads_v.values()):,}", flush=True)

    results: dict = {
        "audit": "V2_VAULT_FINAL_KTWINS_1TO8",
        "weft_phase_version": weft_phase.__version__,
        "split": "VAULT_FINAL_ONLY (chr2, chr8, chr10, chr16, chr20)",
        "params": {"k_twins": 8, "d_min": 200, "d_max": 500, "band_fallback": True, "d_max_fallback": 1500, "thin_bp": 200, "max_events": None},
        "arms": {},
        "a2_overlays": {},
    }

    # 1. Track 1 Somatic (M=5, donor-clustered, uncapped 1:8 K-twins)
    print("\n[1/5] Track 1 Somatic Arms (M=5, k_twins=8, uncapped)...", flush=True)
    t1_v = load_track1_vault(hg38_v, win_ok, fast_lo)
    t1_meta = {
        "SBS7a": "Tier1_Primary", "SBS7d": "Tier1_Primary", "SBS7c": "Tier1_Primary",
        "SBS17a": "Tier1_Primary", "SBS17b": "Tier1_Primary", "SBS1": "Tier1_Primary",
        "SBS5": "Tier2_Promoted_A1", "SBS40": "Tier2_Promoted_A1", "SBS18": "Tier2_Promoted_A1",
        "SBS4_LungNonPCAWG": "Tier2_Promoted_A1", "SBS12": "Tier2_Promoted_A1", "SBS4_LiverICGC": "Tier2_Promoted_A1",
        "SBS2": "Negative_Control", "SBS13": "Negative_Control",
    }
    for ai, arm in enumerate(T1_ALL_ARMS):
        pos_d, grp_d = t1_v[arm]
        res = run_mapfree_scan(
            hg38_v, pos_d, win_ok, mask_radius=5, is_half=False, thin_bp=200,
            max_events=None, k_twins=8, groups_by_c=grp_d, seed=3100 + ai,
        )
        res["track"] = 1
        res["group"] = t1_meta[arm]
        results["arms"][arm] = res
        a1 = res["A1"]
        r12 = a1["rank12"]
        fb = " [200,1500]" if a1.get("band_fallback_triggered") else ""
        print(f"  VF T1 {arm:18s} ({t1_meta[arm]:17s}) n={a1['n_a1_pairs']:6d} Keff={a1['K_eff_mean']:4.2f}{fb:11s} | "
              f"phi={r12['phi_pred_deg']:+6.1f} (w={r12['phi_ci95_width_deg']:5.1f}) R={r12['R_nb']:5.2f} z={r12['snr_z_f0']:5.2f} p={r12['p_FWER']:.4f}", flush=True)
        if t1_meta[arm] == "Tier2_Promoted_A1":
            ov = run_dyad_overlay(hg38_v, dyads_v, pos_d, win_ok, k_mer=3, is_half=False, thin_bp=200, seed=3500 + ai)
            ov.pop("ww_dyad_curve", None)
            results["a2_overlays"][arm] = ov
            a2 = ov["A2"]
            print(f"     -> A2 overlay {arm:18s}: n_in={a2.get('n_in_window',0):7d} phi={a2.get('phi_rate_deg',0):+6.1f} R={a2.get('R_nb',0):5.2f} p={a2.get('p_FWER',1):.4f}", flush=True)

    # 2. Track 2 Retroviral (M=12, k_twins=8, uncapped)
    print("\n[2/5] Track 2 Retroviral Arms (M=12, k_twins=8, uncapped)...", flush=True)
    pfv_cell = load_bed_vault(sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), 0, "hg38", None)
    pfv_nak = load_bed_vault([T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], 0, "hg38", None)
    mlv_pos = load_bed_vault([T2_DIR / "mlv_k562_LaFave_et_al.bed"], 1, "hg19", fast_lo)
    hiv_pos = load_bed_vault([T2_DIR / "gse279615" / f for f in ("GSM8576907_1.bed.gz", "GSM8576908_2.bed.gz", "GSM8576911_5.bed.gz", "GSM8576912_6.bed.gz")], 0, "hg19", fast_lo)

    res_pfv = run_mapfree_scan(hg38_v, pfv_cell, win_ok, mask_radius=12, is_half=True, thin_bp=200, max_events=None, k_twins=8, naked_events_by_c=pfv_nak, seed=4100)
    res_pfv["track"] = 2
    res_pfv["group"] = "Tier1_Primary"
    results["arms"]["PFV_Cellular_vs_Naked"] = res_pfv
    r_pc, r_pn, pr_p = res_pfv["A1"]["rank12"], res_pfv["naked_A1"]["rank12"], res_pfv["paired_cell_vs_naked_A1"]
    print(f"  VF T2 PFV_Cellular  n={res_pfv['A1']['n_a1_pairs']:6d} Keff={res_pfv['A1']['K_eff_mean']:4.2f} | phi={r_pc['phi_pred_deg']:+6.1f} R={r_pc['R_nb']:5.2f} z={r_pc['snr_z_f0']:5.2f} p={r_pc['p_FWER']:.4f}", flush=True)
    print(f"  VF T2 PFV_NakedCtrl n={res_pfv['naked_A1']['n_a1_pairs']:6d} Keff={res_pfv['naked_A1']['K_eff_mean']:4.2f} | phi={r_pn['phi_pred_deg']:+6.1f} R={r_pn['R_nb']:5.2f} z={r_pn['snr_z_f0']:5.2f} p={r_pn['p_FWER']:.4f} | swap diff={pr_p['amp_diff_cell_minus_naked']:+.4f} CI={pr_p['amp_diff_boot95_ci']} p={pr_p['p_swap']:.4f}", flush=True)

    for arm, pos_d, is_h, grp, sd in [
        ("MLV_K562_WT", mlv_pos, True, "Tier1_Primary", 4101),
        ("HIV1_293T_WT", hiv_pos, False, "Broadband_Contrast", 4102),
    ]:
        res = run_mapfree_scan(hg38_v, pos_d, win_ok, mask_radius=12, is_half=is_h, thin_bp=200, max_events=None, k_twins=8, seed=sd)
        res["track"] = 2
        res["group"] = grp
        results["arms"][arm] = res
        r12 = res["A1"]["rank12"]
        print(f"  VF T2 {arm:14s} n={res['A1']['n_a1_pairs']:6d} Keff={res['A1']['K_eff_mean']:4.2f} | phi={r12['phi_pred_deg']:+6.1f} R={r12['R_nb']:5.2f} z={r12['snr_z_f0']:5.2f} p={r12['p_FWER']:.4f}", flush=True)

    # 3. Track 4a UV Damage (M=6, is_half=True, k_twins=8, uncapped)
    print("\n[3/5] Track 4a UV Damage (M=6, is_half=True, k_twins=8, uncapped)...", flush=True)
    uv_cell = load_bed_vault([T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz"], 0, "hg19", fast_lo)
    uv_nak = load_bed_vault([T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz"], 0, "hg19", fast_lo)
    uv_gm = load_bed_vault([T4_DIR / "GSM2585717_GCPDA36.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz"], 4, "hg19", fast_lo)
    uv_64n = load_bed_vault([T4_DIR / "GSM2585711_G-6-4A22.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz"], 4, "hg19", fast_lo)

    res_uv = run_mapfree_scan(hg38_v, uv_cell, win_ok, mask_radius=6, is_half=True, thin_bp=200, max_events=None, k_twins=8, naked_events_by_c=uv_nak, seed=6001)
    res_uv["track"] = 4
    res_uv["group"] = "Tier1_Primary"
    results["arms"]["UV_CPD_Cellular_vs_Naked"] = res_uv
    r_uc, r_un, pr_u = res_uv["A1"]["rank12"], res_uv["naked_A1"]["rank12"], res_uv["paired_cell_vs_naked_A1"]
    print(f"  VF T4 UV_CPD_Cell  n={res_uv['A1']['n_a1_pairs']:7d} Keff={res_uv['A1']['K_eff_mean']:4.2f} | phi={r_uc['phi_pred_deg']:+6.1f} R={r_uc['R_nb']:5.2f} z={r_uc['snr_z_f0']:5.2f} p={r_uc['p_FWER']:.4f}", flush=True)
    print(f"  VF T4 UV_CPD_Naked n={res_uv['naked_A1']['n_a1_pairs']:7d} Keff={res_uv['naked_A1']['K_eff_mean']:4.2f} | phi={r_un['phi_pred_deg']:+6.1f} R={r_un['R_nb']:5.2f} z={r_un['snr_z_f0']:5.2f} p={r_un['p_FWER']:.4f} | swap diff={pr_u['amp_diff_cell_minus_naked']:+.4f} CI={pr_u['amp_diff_boot95_ci']} p={pr_u['p_swap']:.4f}", flush=True)

    for arm, pos_d, grp, sd in [
        ("UV_CPD_GM12878_GSE98025", uv_gm, "Tier1_Primary", 6012),
        ("UV_64PP_NakedDNA_GSE98025", uv_64n, "Negative_Control", 6014),
    ]:
        res = run_mapfree_scan(hg38_v, pos_d, win_ok, mask_radius=6, is_half=True, thin_bp=200, max_events=None, k_twins=8, seed=sd)
        res["track"] = 4
        res["group"] = grp
        results["arms"][arm] = res
        r12 = res["A1"]["rank12"]
        print(f"  VF T4 {arm:26s} n={res['A1']['n_a1_pairs']:7d} Keff={res['A1']['K_eff_mean']:4.2f} | phi={r12['phi_pred_deg']:+6.1f} R={r12['R_nb']:5.2f} z={r12['snr_z_f0']:5.2f} p={r12['p_FWER']:.4f}", flush=True)

    # 4. Track 4c Healthy cfDNA 3 Donors (Short 100-150 5' End + Rescued Mono 160-175 Midpoint A1 & A2)
    print("\n[4/5] Track 4c Healthy cfDNA 3 Donors (Short & Mono, k_twins=8, uncapped)...", flush=True)
    for cname, eid, url, sd in CFDNA_DONORS:
        s_pos, m_pos = load_cfdna_donor_vault(eid, url)
        for sub_lbl, pos_d, grp, s_off in [
            (f"{cname}_Short_100_150_5pEnd", s_pos, "Tier1_Primary", 0),
            (f"{cname}_Mono_160_175_Midpoint", m_pos, "Rescued_Replicating", 50),
        ]:
            res = run_mapfree_scan(hg38_v, pos_d, win_ok, mask_radius=6, is_half=False, thin_bp=200, max_events=None, k_twins=8, seed=sd + s_off)
            res["track"] = 4
            res["group"] = grp
            results["arms"][sub_lbl] = res
            r12 = res["A1"]["rank12"]
            print(f"  VF cfDNA {sub_lbl:31s} n={res['A1']['n_a1_pairs']:6d} Keff={res['A1']['K_eff_mean']:4.2f} | phi={r12['phi_pred_deg']:+6.1f} (w={r12['phi_ci95_width_deg']:5.1f}) R={r12['R_nb']:5.2f} z={r12['snr_z_f0']:5.2f} p={r12['p_FWER']:.4f}", flush=True)
            if "Mono" in sub_lbl:
                ov = run_dyad_overlay(hg38_v, dyads_v, pos_d, win_ok, k_mer=3, is_half=False, thin_bp=200, seed=sd + 80)
                ov.pop("ww_dyad_curve", None)
                results["a2_overlays"][sub_lbl] = ov
                a2 = ov["A2"]
                print(f"     -> A2 overlay {sub_lbl:28s}: n_in={a2.get('n_in_window',0):7d} phi={a2.get('phi_rate_deg',0):+6.1f} R={a2.get('R_nb',0):5.2f} p={a2.get('p_FWER',1):.4f}", flush=True)

    # 5. Track 4d 1000G chr20 Germline (all 6 strata, M=5, k_twins=8, uncapped, automatic [200,1500] fallback on CpG)
    print("\n[5/5] Track 4d 1000G chr20 Germline (M=5, k_twins=8, uncapped, auto [200,1500] fallback)...", flush=True)
    g1k_v = load_1000g_chr20_vault(hg38_v)
    g1k_meta = {
        "Rare_AC2_5_nonCpG": "Tier1_Primary",
        "AC1_nonCpG": "Tier1_Primary",
        "Rare_AC2_5_CpG": "Rescued_Band_Fallback",
        "AC1_CpG": "Exploratory_CpG",
        "Common_AF5pct_nonCpG": "Rescued_Replicating",
        "Common_AF5pct_CpG": "Exploratory_CpG",
    }
    for bi, bname in enumerate(["Rare_AC2_5_nonCpG", "AC1_nonCpG", "Rare_AC2_5_CpG", "AC1_CpG", "Common_AF5pct_nonCpG", "Common_AF5pct_CpG"]):
        arm = f"1000G_chr20_{bname}"
        res = run_mapfree_scan(hg38_v, g1k_v[bname], win_ok, mask_radius=5, is_half=False, thin_bp=200, max_events=None, k_twins=8, band_fallback=True, d_max_fallback=1500, seed=6600 + bi)
        res["track"] = 4
        res["group"] = g1k_meta[bname]
        results["arms"][arm] = res
        a1 = res["A1"]
        r12 = a1["rank12"]
        fb = " [200,1500]" if a1.get("band_fallback_triggered") else ""
        print(f"  VF 1000G {bname:22s} n={a1['n_a1_pairs']:6d} Keff={a1['K_eff_mean']:4.2f}{fb:11s} | phi={r12['phi_pred_deg']:+6.1f} (w={r12['phi_ci95_width_deg']:5.1f}) R={r12['R_nb']:5.2f} z={r12['snr_z_f0']:5.2f} p={r12['p_FWER']:.4f}", flush=True)

    results["runtime_sec"] = round(time.time() - t0, 1)
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {results['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
