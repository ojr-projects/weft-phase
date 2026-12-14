"""Split-Safe Shared Data Loaders & Local Cachers for `investigations/k_twins_power/`.

Supports `split="DEV"` (default) and `split="VAL_DEV"` (replication only).
STRICT INVARIANT: `is_vault_final()` is the VERY FIRST check in every chromosome/parser loop;
`VAULT_FINAL` chromosomes (`chr2, chr8, chr10, chr16, chr20`) are NEVER loaded or read.
"""
from __future__ import annotations

import bisect
import csv
import gzip
import json
import subprocess
import time
import zlib
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from core import (
    DEV_CHROMS,
    REPO_ROOT,
    VAL_DEV_CHROMS,
    is_held_out,
    is_vault_final,
)
from weft_phase.dsp import BASE_LUT, greedy_thin_positions

DATA_DIR = REPO_ROOT / "data"
T2_DIR = DATA_DIR / "tracks" / "track2_integrations"
T3_DIR = DATA_DIR / "tracks" / "track3_tfs"
T4_DIR = DATA_DIR / "tracks" / "track4"
STAGED_DIR = DATA_DIR / "staged"
CACHE_DIR = Path(__file__).resolve().parent / "cache"
GERMLINE_DIR = Path("/home/oliver/code/WEFT/data/germline")
TABIX_BIN = "/home/oliver/micromamba/envs/modtools/bin/tabix"

COMP = str.maketrans("ACGTacgt", "TGCAtgca")

TRACK1_ARMS = [
    "SBS7a", "SBS7a+7b", "SBS7c", "SBS7d",
    "SBS4_LiverICGC", "SBS4_LungNonPCAWG", "SBS22",
    "SBS17b", "SBS17a", "SBS18", "SBS1",
    "SBS2", "SBS13", "SBS9", "SBS5", "SBS40", "SBS3", "SBS12", "MMRd_pool",
]
SINGLE_SIGS = {
    "SBS7a", "SBS7c", "SBS7d", "SBS4", "SBS22", "SBS17b", "SBS17a",
    "SBS18", "SBS1", "SBS2", "SBS13", "SBS9", "SBS5", "SBS40", "SBS3", "SBS12",
}
MMRD_SIGS = ("SBS6", "SBS15", "SBS21", "SBS26", "SBS44")


def split_chroms(split: str) -> set[str]:
    from investigations.corduroy_guard import enforce_corduroy_split_lock

    enforce_corduroy_split_lock(split)
    if split == "DEV":
        return set(DEV_CHROMS["human"])
    if split == "VAL_DEV":
        return set(VAL_DEV_CHROMS["human"])
    raise ValueError(f"Unsupported split={split!r}; only 'DEV' or 'VAL_DEV' permitted.")


def load_hg38_split_and_masks(split: str = "DEV") -> tuple[dict[str, str], dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Load hg38 FASTA sequences, base validity masks, and whole-147bp masks for `split`.

    Caches the boolean base/win147 masks in `cache/` to avoid re-parsing rmsk/TRF gzips.
    """
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")

    t0 = time.time()
    seqs: dict[str, str] = {}
    lens: dict[str, int] = {}
    cur = None
    keep_cur = False
    buf: list[str] = []
    with gzip.open(DATA_DIR / "shared" / "hg38.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    seqs[cur] = "".join(buf)
                    lens[cur] = len(seqs[cur])
                cur = line[1:].split()[0]
                buf = []
                if is_vault_final("human", cur) or is_held_out("human", cur, allow_val_dev=allow_vd) or cur not in target:
                    keep_cur = False
                else:
                    keep_cur = True
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
            lens[cur] = len(seqs[cur])

    mask_cache = CACHE_DIR / f"hg38_{split.lower()}_masks.npz"
    if mask_cache.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(mask_cache, split)
        base_ok = {c: z[f"base_{c}"] for c in sorted(target)}
        win_ok = {c: z[f"win_{c}"] for c in sorted(target)}
        return seqs, base_ok, win_ok

    base_ok = {c: np.zeros(lens[c], dtype=np.bool_) for c in target}
    with gzip.open(DATA_DIR / "ref" / "hg38_k50.umap.bed.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if is_vault_final("human", c) or c not in target:  # VERY FIRST GUARD
                continue
            base_ok[c][max(0, int(p[1])) : min(lens[c], int(p[2]))] = True

    for c in target:
        b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        base_ok[c] &= (b < 4)

    with gzip.open(DATA_DIR / "shared" / "hg38_rmsk.txt.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8:
                continue
            c = p[5]
            if is_vault_final("human", c) or c not in target:  # VERY FIRST GUARD
                continue
            base_ok[c][max(0, int(p[6])) : min(lens[c], int(p[7]))] = False

    trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
    if trf_gz.exists():
        with gzip.open(trf_gz, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                p = line.split("\t")
                if len(p) < 4:
                    continue
                c = p[1]
                if is_vault_final("human", c) or c not in target:  # VERY FIRST GUARD
                    continue
                base_ok[c][max(0, int(p[2])) : min(lens[c], int(p[3]))] = False

    win_ok: dict[str, np.ndarray] = {}
    for c in sorted(target):
        ok = base_ok[c]
        n = ok.size
        cs = np.concatenate(([0], np.cumsum(~ok, dtype=np.int32)))
        w = np.zeros(n, dtype=np.bool_)
        w[73 : n - 74] = (cs[147 : n] - cs[0 : n - 147]) == 0
        win_ok[c] = w

    save_d: dict[str, np.ndarray] = {}
    for c in sorted(target):
        save_d[f"base_{c}"] = base_ok[c]
        save_d[f"win_{c}"] = win_ok[c]
    np.savez_compressed(mask_cache, **save_d)
    print(f"  [hg38 {split}] Loaded & cached masks in {time.time() - t0:.1f}s", flush=True)
    return seqs, base_ok, win_ok


def load_hg19_split(split: str = "DEV") -> dict[str, str]:
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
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
                if is_vault_final("human", cur) or is_held_out("human", cur, allow_val_dev=allow_vd) or cur not in target:
                    keep_cur = False
                else:
                    keep_cur = True
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            seqs[cur] = "".join(buf)
    return seqs


class FastChainLiftOverSplit:
    """Vectorized 1-bp chain-block liftover (hg19 -> hg38) restricted strictly to `split`."""

    def __init__(self, chain_gz: Path, split: str = "DEV"):
        keep_chroms = split_chroms(split)
        allow_vd = (split == "VAL_DEV")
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
                    if is_vault_final("human", t_name) or is_held_out("human", t_name, allow_val_dev=allow_vd) or t_name not in keep_chroms:
                        keep_chain = False
                        continue
                    if is_vault_final("human", q_name) or is_held_out("human", q_name, allow_val_dev=allow_vd) or q_name not in keep_chroms:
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

        self.chrom_list = sorted(keep_chroms)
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

    def lift_batch(self, chrom: str, pos0: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        st = self.starts[chrom]
        en = self.ends[chrom]
        if st.size == 0 or pos0.size == 0:
            z = np.zeros(pos0.size, dtype=np.bool_)
            e = np.zeros(pos0.size, dtype=np.int64)
            return z, e, e
        idx = np.searchsorted(st, pos0, side="right") - 1
        ic = np.maximum(idx, 0)
        in_blk = (idx >= 0) & (pos0 < en[ic])
        off = pos0 - st[ic]
        q_pos = self.q_starts[chrom][ic] + self.q_strands[chrom][ic] * off
        return in_blk & (self.q_strands[chrom][ic] == 1), self.q_cidx[chrom][ic], q_pos


def _canon_mut_key(tri: str, ref: str, alt: str) -> tuple[str, str] | None:
    tri = tri.upper()
    ref = ref.upper()
    alt = alt.upper()
    if len(tri) != 3 or any(b not in "ACGT" for b in tri) or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
        return None
    if tri[1] != ref:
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
        s_idx = {s: i for i, s in enumerate(sigs)}
        i7a, i7b = s_idx["SBS7a"], s_idx["SBS7b"]
        mmrd_idx = [s_idx[s] for s in MMRD_SIGS if s in s_idx]
        for row in r:
            sp = row[0]
            pcawg_all_ids.add(sp)
            vals = np.array([float(x) for x in row[4:]], dtype=np.float64)
            best_i = int(np.argmax(vals))
            best_s = sigs[best_i]
            best_p = float(vals[best_i])
            hits = []
            if best_p >= 0.70:
                if best_s == "SBS4":
                    if sp_to_proj.get(sp, "").startswith("LI") or sp_to_proj.get(sp, "") == "LIRI-JP":
                        hits.append("SBS4_LiverICGC")
                elif best_s in SINGLE_SIGS:
                    hits.append(best_s)
            if float(vals[i7a] + vals[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                hits.append("SBS7a+7b")
            if float(vals[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                hits.append("MMRd_pool")
            if hits:
                pcawg_lut[(sp, row[2], row[3])] = tuple(hits)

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
        cs_idx = {s: i for i, s in enumerate(common_sigs)}
        i7a, i7b = cs_idx["SBS7a"], cs_idx["SBS7b"]
        mmrd_idx = [cs_idx[s] for s in MMRD_SIGS if s in cs_idx]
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
                hits = []
                if best_p >= 0.70:
                    if best_s == "SBS4":
                        if "Lung" in ct:
                            hits.append("SBS4_LungNonPCAWG")
                    elif best_s in SINGLE_SIGS:
                        hits.append(best_s)
                if float(probs[i7a] + probs[i7b]) >= 0.70 and best_s in ("SBS7a", "SBS7b"):
                    hits.append("SBS7a+7b")
                if float(probs[mmrd_idx].sum()) >= 0.70 and best_s in MMRD_SIGS:
                    hits.append("MMRd_pool")
                if hits:
                    nonp_lut[(samp, ctx_key[0], ctx_key[1])] = tuple(hits)

    return pcawg_lut, nonp_lut, aliquot_to_sp


def load_track1_somatic(
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
) -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    """Load & cache all 19 Track 1 somatic signatures on `split` (200-bp within-donor thinned, whole-147bp valid).

    Returns dict arm -> (pos_by_c, donor_by_c).
    """
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    cache_path = CACHE_DIR / f"track1_{split.lower()}_win147.npz"

    if cache_path.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(cache_path, split)
        out: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {}
        for a in TRACK1_ARMS:
            p_d, d_d = {}, {}
            for c in sorted(target):
                p_d[c] = z[f"{a}__{c}__p"]
                d_d[c] = z[f"{a}__{c}__d"]
            out[a] = (p_d, d_d)
        return out

    t0 = time.time()
    print(f"  [Track 1 {split}] Parsing PCAWG + nonPCAWG & caching...", flush=True)
    hg19_seqs = load_hg19_split(split)
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split=split)
    pcawg_lut, nonp_lut, aliquot_to_sp = _build_signature_lookups()
    c_list = fast_lo.chrom_list
    raw_by_arm_c: dict[str, dict[str, list[tuple[int, int, str]]]] = {a: {c: [] for c in c_list} for a in TRACK1_ARMS}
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
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                continue
            if c not in target or p[ivt] != "SNP":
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
                raw_by_arm_c[a][c].append((pos0, did, rb))

    np_gz = DATA_DIR / "shared" / "nonpcawg" / "WGS_Other.20180413.simple.gz"
    with gzip.open(np_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 10:
                continue
            c = p[5] if p[5].startswith("chr") else ("chr" + p[5])
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                continue
            if c not in target or p[4] not in ("SNP", "SNV") or p[3] not in ("GRCh37", "hg19"):
                continue
            pos0 = int(p[6]) - 1
            s19 = hg19_seqs[c]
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
                raw_by_arm_c[a][c].append((pos0, did, rb))

    out: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {}
    save_d: dict[str, np.ndarray] = {}
    for a in TRACK1_ARMS:
        by_c_lists: dict[str, tuple[list[np.ndarray], list[np.ndarray]]] = {c: ([], []) for c in c_list}
        for c in c_list:
            if is_vault_final("human", c):  # VERY FIRST GUARD
                continue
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
                m_t = q_ci == ti
                if not np.any(m_t):
                    continue
                tp, td, tr = q_pos[m_t], dids[m_t], rbs[m_t]
                s38 = hg38_seqs[tc]
                w38 = win_ok[tc]
                inb = (tp >= 80) & (tp < len(s38) - 80)
                tp, td, tr = tp[inb], td[inb], tr[inb]
                if tp.size == 0:
                    continue
                vm = w38[tp]
                tp, td, tr = tp[vm], td[vm], tr[vm]
                if tp.size == 0:
                    continue
                s_bytes = np.frombuffer(s38.encode("ascii"), dtype=np.uint8)
                ref_ok = s_bytes[tp] == tr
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
                for idx_k in range(tp.size):
                    dc = int(td[idx_k])
                    pc = int(tp[idx_k])
                    if dc != last_d or (pc - last_p) >= 200:
                        keep[idx_k] = True
                        last_d = dc
                        last_p = pc
                tp, td = tp[keep], td[keep]
                po = np.argsort(tp)
                p_d[tc] = tp[po]
                d_d[tc] = td[po]
            save_d[f"{a}__{tc}__p"] = p_d[tc]
            save_d[f"{a}__{tc}__d"] = d_d[tc]
        out[a] = (p_d, d_d)
    np.savez_compressed(cache_path, **save_d)
    print(f"  [Track 1 {split}] Cached {len(TRACK1_ARMS)} arms in {time.time() - t0:.1f}s", flush=True)
    return out


def load_track2_arm(
    arm_name: str,
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit | None = None,
    seed: int = 4001,
) -> tuple[dict[str, np.ndarray], bool, str]:
    """Load & cache a Track 2 retroviral/TE arm on `split`. Returns (pos_by_c, is_half, match_mode)."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    specs = {
        "PFV_Cellular_WT_hg38": (sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp"),
        "PFV_InVitro_NakedDNA_hg38": ([T2_DIR / "gse97973" / "GSM2584468_PFV_invitro_BfaI_Sept2015_hg38_2bp.bed.gz"], "hg38", "pfv_2bp"),
        "MLV_K562_WT": ([T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp"),
        "HIV1_293T_WT": ([T2_DIR / "gse279615" / f for f in ("GSM8576907_1.bed.gz", "GSM8576908_2.bed.gz", "GSM8576911_5.bed.gz", "GSM8576912_6.bed.gz")], "hg19", "hiv_1bp"),
        "HIV1_HeLa_All_Matched": (sorted((T2_DIR / "gse264150").glob("GSM*_HeLa_*.bed.gz")), "hg19", "hiv_1bp"),
        "piggyBat_WT_HCT116_hg38": (sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_LERE_*.bed.gz")), "hg38", "pbat_ttaa"),
        "piggyBat_Mut_HCT116_hg38": (sorted((T2_DIR / "gse245531").glob("GSM*_Pbat_mut_*.bed.gz")), "hg38", "pbat_ttaa"),
    }
    files, build, cmode = specs[arm_name]
    is_half = (cmode != "hiv_1bp")
    match_mode = "ttaa" if cmode == "pbat_ttaa" else "3mer"

    cache_path = CACHE_DIR / f"track2_{arm_name}_{split.lower()}.npz"
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    if cache_path.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(cache_path, split)
        return {c: z[c] for c in sorted(target)}, is_half, match_mode

    raw_by_c: dict[str, set[int]] = {c: set() for c in target}
    for fp in files:
        op = gzip.open if fp.suffix == ".gz" else open
        with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                    continue
                if c not in target:
                    continue
                s = int(p[1])
                st = p[5] if len(p) >= 6 else "+"
                if cmode == "pfv_2bp":
                    pos = s
                elif cmode == "hiv_1bp":
                    pos = s
                elif cmode == "mlv_4bp":
                    pos = s + 1
                elif cmode == "pbat_ttaa":
                    pos = (s - 2) if st == "+" else (s + 1)
                else:
                    raise ValueError(cmode)
                raw_by_c[c].add(pos)

    by_c_hg38: dict[str, list[np.ndarray]] = {c: [] for c in target}
    if build == "hg38":
        for c in sorted(target):
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size:
                by_c_hg38[c].append(arr)
    else:
        if fast_lo is None:
            fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split=split)
        for c in sorted(target):
            arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
            if arr.size == 0:
                continue
            ok, q_ci, q_pos = fast_lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(fast_lo.chrom_list):
                if is_vault_final("human", tc):
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_hg38[tc].append(q_pos[m])

    thinned: dict[str, np.ndarray] = {}
    for c in sorted(target):
        if not by_c_hg38[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_hg38[c]))
        L_c = len(hg38_seqs[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        wmask = (win_ok[c][arr] & win_ok[c][arr + 1]) if is_half else win_ok[c][arr]
        arr = arr[wmask]
        if cmode == "pbat_ttaa" and arr.size > 0:
            s_c = hg38_seqs[c]
            arr = np.array([p for p in arr.tolist() if s_c[p - 1 : p + 3] == "TTAA"], dtype=np.int64)
        thinned[c] = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))

    np.savez_compressed(cache_path, **thinned)
    return thinned, is_half, match_mode


def load_bed_positions_split(
    path: Path,
    split: str,
    shift_start: int = 0,
    max_lines_per_chrom: int = 400_000,
) -> dict[str, np.ndarray]:
    """Stream gzipped BED strictly on `split` chroms with deterministic stride for massive files."""
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    by_c: dict[str, list[int]] = {c: [] for c in target}
    seen_c: dict[str, int] = defaultdict(int)
    sz_mb = path.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                continue
            if c not in target:
                continue
            seen_c[c] += 1
            if stride > 1 and (seen_c[c] % stride) != 0:
                continue
            if len(by_c[c]) < max_lines_per_chrom:
                by_c[c].append(int(p[1]) + shift_start)
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def _filter_lift_thin(
    raw_by_c: dict[str, np.ndarray],
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    is_half: bool,
    lo: FastChainLiftOverSplit | None,
    seed: int,
    max_raw_per_c: int = 800_000,
) -> dict[str, np.ndarray]:
    rng = np.random.default_rng(seed)
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    by_c_tgt: dict[str, list[np.ndarray]] = {c: [] for c in target}
    for c in sorted(target):
        if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
            continue
        arr = raw_by_c.get(c, np.empty(0, dtype=np.int64))
        if arr.size == 0:
            continue
        arr = np.unique(arr)
        if arr.size > max_raw_per_c:
            arr = np.sort(rng.choice(arr, size=max_raw_per_c, replace=False))
        if lo is None:
            by_c_tgt[c].append(arr)
        else:
            ok, q_ci, q_pos = lo.lift_batch(c, arr)
            if not np.any(ok):
                continue
            q_ci, q_pos = q_ci[ok], q_pos[ok]
            for ti, tc in enumerate(lo.chrom_list):
                if is_vault_final("human", tc):
                    continue
                m = q_ci == ti
                if np.any(m):
                    by_c_tgt[tc].append(q_pos[m])

    thinned: dict[str, np.ndarray] = {}
    for c in sorted(target):
        if not by_c_tgt[c]:
            thinned[c] = np.empty(0, dtype=np.int64)
            continue
        arr = np.unique(np.concatenate(by_c_tgt[c]))
        L_c = len(hg38_seqs[c])
        arr = arr[(arr >= 80) & (arr < L_c - 80)]
        wmask = (win_ok[c][arr] & win_ok[c][arr + 1]) if is_half else win_ok[c][arr]
        arr = arr[wmask]
        thinned[c] = greedy_thin_positions(arr, min_dist=200, seed=seed + (zlib.crc32(c.encode("ascii")) % 10000))
    return thinned


def _stream_cfdna_region(args: tuple[str, str, str]) -> tuple[str, list[int], list[int]]:
    bgz_url, chrom, rng_s = args
    if is_vault_final("human", chrom):  # VERY FIRST GUARD
        return chrom, [], []
    proc = subprocess.Popen([TABIX_BIN, bgz_url, f"{chrom}:{rng_s}"], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    s_list: list[int] = []
    m_list: list[int] = []
    i_s = i_m = 0
    for line in proc.stdout:
        p = line.split("\t")
        if is_vault_final("human", p[0]):  # VERY FIRST PER-LINE GUARD
            continue
        if int(p[3]) < 30:
            continue
        s, e = int(p[1]), int(p[2])
        flen = e - s
        if 100 <= flen <= 150:
            i_s += 1
            if (i_s % 3) == 0:
                st = p[4].strip()
                s_list.append(s if st == "+" else (e - 1))
        elif 160 <= flen <= 175:
            i_m += 1
            if (i_m % 8) == 0:
                m_list.append((s + e) // 2)
    proc.wait()
    return chrom, s_list, m_list


def load_cfdna_ih02_split(
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    """Stream & cache FinaleDB IH02 (EE86275) short 5' ends and mono midpoints on `split`."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    target = split_chroms(split)
    cache_path = CACHE_DIR / f"cfdna_ih02_{split.lower()}.npz"
    if cache_path.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(cache_path, split)
        return (
            {c: z[f"short_{c}"] for c in sorted(target)},
            {c: z[f"mono_{c}"] for c in sorted(target)},
        )

    bgz_url = "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86275/hg38/EE86275.hg38.frag.tsv.bgz"
    if split == "DEV":
        regions = [
            ("chr1", "20000000-40000000"), ("chr3", "20000000-40000000"), ("chr5", "20000000-40000000"),
            ("chr7", "20000000-40000000"), ("chr9", "20000000-38000000"), ("chr11", "20000000-40000000"),
            ("chr13", "25000000-45000000"), ("chr15", "25000000-45000000"), ("chr17", "10000000-30000000"),
            ("chr19", "10000000-35000000"), ("chr22", "18000000-48000000"),
        ]
    else:
        regions = [
            ("chr4", "20000000-50000000"), ("chr6", "20000000-50000000"),
            ("chr12", "20000000-50000000"), ("chr14", "25000000-55000000"),
            ("chr18", "15000000-45000000"), ("chr21", "15000000-45000000"),
        ]

    t0 = time.time()
    print(f"  [cfDNA IH02 {split}] Streaming {len(regions)} windows via tabix (6 workers)...", flush=True)
    raw_short: dict[str, list[int]] = {c: [] for c in target}
    raw_mono: dict[str, list[int]] = {c: [] for c in target}
    with ThreadPoolExecutor(max_workers=6) as ex:
        for c, sl, ml in ex.map(_stream_cfdna_region, [(bgz_url, c, r) for c, r in regions]):
            if is_vault_final("human", c) or c not in target:
                continue
            raw_short[c].extend(sl)
            raw_mono[c].extend(ml)

    short_t = _filter_lift_thin(
        {c: np.array(v, dtype=np.int64) for c, v in raw_short.items()},
        split, hg38_seqs, win_ok, is_half=False, lo=None, seed=6201,
    )
    mono_t = _filter_lift_thin(
        {c: np.array(v, dtype=np.int64) for c, v in raw_mono.items()},
        split, hg38_seqs, win_ok, is_half=False, lo=None, seed=6202,
    )
    save_d = {}
    for c in sorted(target):
        save_d[f"short_{c}"] = short_t[c]
        save_d[f"mono_{c}"] = mono_t[c]
    np.savez_compressed(cache_path, **save_d)
    print(f"  [cfDNA IH02 {split}] Cached in {time.time() - t0:.1f}s (short={sum(v.size for v in short_t.values()):,}, mono={sum(v.size for v in mono_t.values()):,})", flush=True)
    return short_t, mono_t


def load_1000g_germline_split(
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
) -> dict[str, dict[str, np.ndarray]]:
    """Load local 1000G VCF (chr22 for DEV, chr18 for VAL_DEV; NEVER chr20) into AC=1, AC=2..5, AF>=0.05 buckets."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    chrom_pick = "chr22" if split == "DEV" else "chr18"
    cache_path = CACHE_DIR / f"germline_1000g_{chrom_pick}_{split.lower()}.npz"
    buckets = (
        "AC1_nonCpG", "AC1_CpG",
        "Rare_AC2_5_nonCpG", "Rare_AC2_5_CpG",
        "Common_AF5pct_nonCpG", "Common_AF5pct_CpG",
    )
    if cache_path.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(cache_path, split)
        return {b: {c: z[f"{b}__{c}"] for c in sorted(target)} for b in buckets}

    vcf_path = GERMLINE_DIR / f"1000g_30x_{chrom_pick}.annotated.vcf.gz"
    if is_vault_final("human", chrom_pick):  # hard guard
        raise RuntimeError(f"Attempted to open VAULT_FINAL germline VCF {chrom_pick}")

    t0 = time.time()
    print(f"  [1000G {chrom_pick}] Streaming {vcf_path.name}...", flush=True)
    raw: dict[str, list[int]] = {b: [] for b in buckets}
    s_c = hg38_seqs[chrom_pick]
    L_c = len(s_c)
    with gzip.open(vcf_path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            p = line.split("\t", 8)
            c = p[0] if p[0].startswith("chr") else ("chr" + p[0])
            if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                continue
            if c != chrom_pick or p[6] not in ("PASS", "."):
                continue
            ref, alt = p[3], p[4]
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                continue
            ac = -1
            af = -1.0
            for tok in p[7].split(";", 4):
                if tok.startswith("AC="):
                    try:
                        ac = int(tok[3:])
                    except ValueError:
                        ac = -1
                elif tok.startswith("AF="):
                    try:
                        af = float(tok[3:])
                    except ValueError:
                        af = -1.0
            if ac == 1:
                tier = "AC1"
            elif 2 <= ac <= 5:
                tier = "Rare_AC2_5"
            elif af >= 0.05:
                tier = "Common_AF5pct"
            else:
                continue
            pos0 = int(p[1]) - 1
            if pos0 < 80 or pos0 >= L_c - 80:
                continue
            is_cpg = (ref == "C" and alt == "T" and s_c[pos0 + 1] == "G") or (ref == "G" and alt == "A" and s_c[pos0 - 1] == "C")
            raw[f"{tier}_{'CpG' if is_cpg else 'nonCpG'}"].append(pos0)

    out: dict[str, dict[str, np.ndarray]] = {}
    save_d: dict[str, np.ndarray] = {}
    w_c = win_ok[chrom_pick]
    for bi, b in enumerate(buckets):
        arr = np.unique(np.array(raw[b], dtype=np.int64))
        arr = arr[w_c[arr]]
        arr_t = greedy_thin_positions(arr, min_dist=200, seed=6600 + bi + (0 if split == "DEV" else 100))
        d_b = {c: (arr_t if c == chrom_pick else np.empty(0, dtype=np.int64)) for c in sorted(target)}
        out[b] = d_b
        for c in sorted(target):
            save_d[f"{b}__{c}"] = d_b[c]
    np.savez_compressed(cache_path, **save_d)
    print(f"  [1000G {chrom_pick}] Cached in {time.time() - t0:.1f}s", flush=True)
    return out


def load_track4_uv_arm(
    arm_name: str,
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit | None = None,
) -> tuple[dict[str, np.ndarray], bool]:
    """Load & cache Track 4 UV arm (`UV_CPD_Cellular_GSE119249`, `UV_CPD_NakedDNA_GSE119249`, `UV_CPD_GM12878_GSE98025`, `UV_64PP_NakedDNA_GSE98025`)."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    specs = {
        "UV_CPD_Cellular_GSE119249": (T4_DIR / "GSE119249_CPDs_UV_cellular.bed.gz", 0, True, 6001),
        "UV_CPD_NakedDNA_GSE119249": (T4_DIR / "GSE119249_CPDs_UV_naked.bed.gz", 0, True, 6002),
        "UV_CPD_GM12878_GSE98025": (T4_DIR / "GSM2585717_GCPDA36.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz", 4, True, 6012),
        "UV_64PP_NakedDNA_GSE98025": (T4_DIR / "GSM2585711_G-6-4A22.1.cu.bo.hg19.coToBa.coToBe.unSo.coBeToSiFr.slBeb6.coToFiRa10.soBe.coBeToFa.gePyDi.soBe.bed.gz", 4, True, 6014),
    }
    fpath, shift_start, is_half, seed = specs[arm_name]
    target = split_chroms(split)
    cache_path = CACHE_DIR / f"track4_{arm_name}_{split.lower()}.npz"
    if cache_path.exists():
        from investigations.corduroy_guard import guarded_np_load

        z = guarded_np_load(cache_path, split)
        return {c: z[c] for c in sorted(target)}, is_half

    if fast_lo is None:
        fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split=split)
    raw = load_bed_positions_split(fpath, split=split, shift_start=shift_start)
    thinned = _filter_lift_thin(raw, split, hg38_seqs, win_ok, is_half=is_half, lo=fast_lo, seed=seed)
    np.savez_compressed(cache_path, **thinned)
    return thinned, is_half


def _greedy_thin_scored(
    pos: np.ndarray,
    strands: np.ndarray,
    scores: np.ndarray,
    min_dist: int = 200,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if pos.size <= 1:
        return pos, strands, scores
    order = np.argsort(-scores, kind="mergesort")
    kept_b: dict[int, list[int]] = {}
    keep_idx = []
    for idx in order:
        p = int(pos[idx])
        b = p // min_dist
        clash = False
        for nb in (b - 1, b, b + 1):
            lst = kept_b.get(nb)
            if lst:
                for q in lst:
                    if abs(p - q) < min_dist:
                        clash = True
                        break
            if clash:
                break
        if not clash:
            keep_idx.append(int(idx))
            kept_b.setdefault(b, []).append(p)
    keep_arr = np.array(keep_idx, dtype=np.int64)
    p_k, s_k, sc_k = pos[keep_arr], strands[keep_arr], scores[keep_arr]
    ord_p = np.argsort(p_k)
    return p_k[ord_p], s_k[ord_p], sc_k[ord_p]


def load_unibind_tf_split(
    tf: str,
    split: str,
    hg38_seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], dict[str, np.ndarray], int, bool]:
    """Split-safe UniBind DAMO loader for `split` ('DEV' or 'VAL_DEV'; blocks VAULT_FINAL first-line)."""
    target = split_chroms(split)
    allow_vd = (split == "VAL_DEV")
    tf_dir = T3_DIR / "unibind" / tf
    bed_files = sorted(tf_dir.glob("*.bed")) if tf_dir.exists() else []

    width_counts: dict[int, int] = {}
    for bf in bed_files:
        if bf.stat().st_size < 50:
            continue
        with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
            for idx_l, line in enumerate(fh):
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                c = p[0]
                if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                    continue
                if c not in target:
                    continue
                w = int(p[2]) - int(p[1])
                if 5 <= w <= 40:
                    width_counts[w] = width_counts.get(w, 0) + 1
                if idx_l > 5000:
                    break
    if not width_counts:
        empty = {c: (np.empty(0, np.int64), np.empty(0, np.int8), np.empty(0, np.float32)) for c in target}
        return empty, {c: np.empty(0, np.int64) for c in target}, 10, True
    dom_w = max(width_counts.items(), key=lambda kv: kv[1])[0]
    is_half = (dom_w % 2 == 0)

    raw_all_by_c: dict[str, list[int]] = {c: [] for c in target}
    best_by_c: dict[str, dict[int, tuple[int, float]]] = {c: {} for c in target}
    for bf in bed_files:
        if bf.stat().st_size < 50:
            continue
        with open(bf, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                c = p[0]
                if is_vault_final("human", c) or is_held_out("human", c, allow_val_dev=allow_vd):  # VERY FIRST GUARD
                    continue
                if c not in target:
                    continue
                s, e = int(p[1]), int(p[2])
                w = e - s
                if w < 5 or w > 40:
                    continue
                pos = (s + w // 2) if (w % 2 == 1) else (s + w // 2 - 1)
                raw_all_by_c[c].append(pos)
                if w != dom_w:
                    continue
                sc = float(p[4])
                st = 1 if p[5] == "+" else -1
                prev = best_by_c[c].get(pos)
                if prev is None or sc > prev[1]:
                    best_by_c[c][pos] = (st, sc)

    thinned: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    all_bound_sorted: dict[str, np.ndarray] = {}
    for c in sorted(target):
        if is_vault_final("human", c):
            continue
        all_bound_sorted[c] = np.unique(np.array(raw_all_by_c[c], dtype=np.int64)) if raw_all_by_c[c] else np.empty(0, dtype=np.int64)
        d_c = best_by_c[c]
        if not d_c:
            thinned[c] = (np.empty(0, np.int64), np.empty(0, np.int8), np.empty(0, np.float32))
            continue
        pos = np.fromiter(d_c.keys(), dtype=np.int64, count=len(d_c))
        st = np.fromiter((v[0] for v in d_c.values()), dtype=np.int8, count=len(d_c))
        sc = np.fromiter((v[1] for v in d_c.values()), dtype=np.float32, count=len(d_c))
        L_c = len(hg38_seqs[c])
        ok = (pos >= 80) & (pos < L_c - 80)
        pos, st, sc = pos[ok], st[ok], sc[ok]
        wmask = win_ok[c][pos] & win_ok[c][pos + 1]
        pos, st, sc = pos[wmask], st[wmask], sc[wmask]
        thinned[c] = _greedy_thin_scored(pos, st, sc, min_dist=200)
    return thinned, all_bound_sorted, dom_w, is_half


def build_empirical_pwm_split(
    bound_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    hg38_codes: dict[str, np.ndarray],
    dom_w: int,
    is_half: bool,
    split: str,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    target = split_chroms(split)
    counts = np.full((4, dom_w), 0.5, dtype=np.float64)
    left_off = (dom_w // 2 - 1) if is_half else (dom_w // 2)
    for c in sorted(target):
        if is_vault_final("human", c):
            continue
        bp, bst, _ = bound_by_c[c]
        if bp.size == 0:
            continue
        arr_c = hg38_codes[c]
        starts = bp - left_off
        idx_mat = starts[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]
        seq_m = arr_c[idx_mat]
        neg = bst < 0
        if np.any(neg):
            sm_neg = seq_m[neg][:, ::-1]
            seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
        for k in range(dom_w):
            col = seq_m[:, k]
            for b_i in range(4):
                counts[b_i, k] += float(np.sum(col == b_i))
    probs = counts / counts.sum(axis=0, keepdims=True)
    pwm_fwd = np.log2(probs / 0.25).astype(np.float32)
    pwm_rev = pwm_fwd[::-1, ::-1].copy()

    bound_scores: dict[str, np.ndarray] = {}
    for c in sorted(target):
        if is_vault_final("human", c):
            continue
        bp, bst, _ = bound_by_c[c]
        if bp.size == 0:
            bound_scores[c] = np.empty(0, dtype=np.float32)
            continue
        arr_c = hg38_codes[c]
        starts = bp - left_off
        idx_mat = starts[:, None] + np.arange(dom_w, dtype=np.int64)[None, :]
        seq_m = arr_c[idx_mat]
        neg = bst < 0
        if np.any(neg):
            sm_neg = seq_m[neg][:, ::-1]
            seq_m[neg] = np.where(sm_neg < 4, 3 - sm_neg, 4)
        sc = np.zeros(bp.size, dtype=np.float32)
        for k in range(dom_w):
            bk = np.minimum(seq_m[:, k], 3)
            sc += np.where(seq_m[:, k] < 4, pwm_fwd[bk, k], -5.0)
        bound_scores[c] = sc
    return pwm_fwd, pwm_rev, bound_scores
