#!/usr/bin/env python3
"""Stage 2 DEV-Only Comprehensive Benchmark for Corduroy Translational Positioning (Q1-Q4).

STRICT SPLIT GUARD:
- Uses ONLY pre-registered DEV chromosomes (`chr1,3,5,7,9,11,13,15,17,19,22` for hg38; `chr2L, chr3L` for dm6).
- Every parser loop checks `if c not in DEV_SET: continue` as its VERY FIRST statement.
- NEVER touches VAL_DEV or VAULT_FINAL.
"""
from __future__ import annotations

import glob
import gzip
import json
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import (
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
    load_unibind_tf_split,
    FastChainLiftOverSplit,
)

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
HG38_DEV_SET = set(HG38_DEV_CHROMS)
DM6_DEV_CHROMS = ("chr2L", "chr3L")
DM6_DEV_SET = set(DM6_DEV_CHROMS)

TEMPLATE_PATH = Path(__file__).resolve().parent / "results" / "mm9_translational_template_dev.json"
OUT_JSON = Path(__file__).resolve().parent / "results" / "stage2_dev_results.json"

DATA_DIR = REPO_ROOT / "data"
CACHE_DIR = REPO_ROOT / "investigations" / "k_twins_power" / "cache"
CHIP_DIR = Path("/home/oliver/data/chip/_downloads")
GTF_PATH = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
DM6_DIR = Path("/home/oliver/data/weft_phase_ext/dm6")
TABIX_BIN = "/home/oliver/micromamba/envs/modtools/bin/tabix"
TBI_CWD = str(REPO_ROOT / "data" / "tracks" / "track4")
EE86275_URL = "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org/entries/EE86275/hg38/EE86275.hg38.frag.tsv.bgz"


def _summarize_scan(res: dict, keep_profiles: bool = True) -> dict:
    out = {
        "n_input": res["n_input"],
        "n_valid_whole501bp": res["n_valid_whole501bp"],
        "n_thinned": res["n_thinned"],
        "n_matched_pairs": res["n_matched_pairs"],
        "n_clusters": res["n_clusters"],
        "k_eff_mean": res["k_eff_mean"],
        "q1": res["q1"],
        "q2": res["q2"],
        "q3": res["q3"],
        "q4": res["q4"],
        "warning": res["warning"],
    }
    if keep_profiles:
        out["x_comp"] = res["x_comp"]
        out["x_stft"] = res["x_stft"]
        out["delta_gc_smooth15"] = res["delta_gc_smooth15"]
        out["delta_poly_at_smooth15"] = res["delta_poly_at_smooth15"]
        out["delta_aa_minus_tt_smooth15"] = res["delta_aa_minus_tt_smooth15"]
        out["delta_p_incoh"] = res["delta_p_incoh"]
        out["p_coh"] = res["p_coh"]
    return out


def _cap_positions(by_c: dict[str, np.ndarray], max_n: int, seed: int = 42) -> dict[str, np.ndarray]:
    tot = sum(int(v.size) for v in by_c.values())
    if tot <= max_n or tot == 0:
        return by_c
    frac = max_n / float(tot)
    rng = np.random.default_rng(seed)
    out = {}
    for c in sorted(by_c.keys()):
        arr = by_c[c]
        k = max(1, int(round(arr.size * frac))) if arr.size > 0 else 0
        if k < arr.size:
            idx = np.sort(rng.choice(arr.size, size=k, replace=False))
            out[c] = arr[idx]
        else:
            out[c] = arr
    return out


def _load_tsv_hg38_dev(path: Path, col: int = 1, skip: int = 1) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for _ in range(skip):
            fh.readline()
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            by_c[c].append(int(p[col]))
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_encode_narrowpeak_summits_dev(path: Path) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 10:
                continue
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            summit = int(p[1]) + int(p[9])
            by_c[c].append(summit)
    return {c: np.unique(np.asarray(by_c[c], dtype=np.int64)) for c in HG38_DEV_CHROMS}


def _load_pfv_rq_dev(hg38_seqs: dict[str, str], win147_ok: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    raw_by_c: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    for fp in sorted((DATA_DIR / "tracks" / "track2_integrations" / "gse97973").glob("GSM*_PFV_*_RQ_*.bed.gz")):
        with gzip.open(fp, "rt", encoding="ascii", errors="ignore") as fh:
            for line in fh:
                if line.startswith(("track", "browser", "#")):
                    continue
                p = line.split("\t")
                if len(p) < 3:
                    continue
                c = p[0]
                if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                    continue
                raw_by_c[c].append(int(p[1]))
    out = {}
    for c in HG38_DEV_CHROMS:
        arr = np.unique(np.asarray(raw_by_c[c], dtype=np.int64))
        arr = arr[(arr >= 252) & (arr < len(hg38_seqs[c]) - 252)]
        arr = arr[win147_ok[c][arr]]
        out[c] = arr
    return out


def _load_uv_stranded_dev(bed_gz: Path, hg38_seqs: dict[str, str], lo: FastChainLiftOverSplit, max_raw: int = 400_000) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    by_c_pos: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    by_c_str: dict[str, list[int]] = {c: [] for c in HG38_DEV_CHROMS}
    seen: dict[str, int] = defaultdict(int)
    sz_mb = bed_gz.stat().st_size / 1e6
    stride = 25 if sz_mb > 700 else (12 if sz_mb > 250 else 1)
    with gzip.open(bed_gz, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 6:
                continue
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            seen[c] += 1
            if stride > 1 and (seen[c] % stride) != 0:
                continue
            if len(by_c_pos[c]) < 150_000:
                by_c_pos[c].append(int(p[1]))
                by_c_str[c].append(1 if p[5].strip() == "+" else -1)

    out_p: dict[str, list[np.ndarray]] = {c: [] for c in HG38_DEV_CHROMS}
    out_s: dict[str, list[np.ndarray]] = {c: [] for c in HG38_DEV_CHROMS}
    for c in HG38_DEV_CHROMS:
        arr = np.asarray(by_c_pos[c], dtype=np.int64)
        st = np.asarray(by_c_str[c], dtype=np.int8)
        if arr.size == 0:
            continue
        ok, q_ci, q_pos = lo.lift_batch(c, arr)
        if not np.any(ok):
            continue
        q_ci, q_pos, st_ok = q_ci[ok], q_pos[ok], st[ok]
        for ti, tc in enumerate(lo.chrom_list):
            if tc not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            m = q_ci == ti
            if np.any(m):
                out_p[tc].append(q_pos[m])
                out_s[tc].append(st_ok[m])
    fin_p, fin_s = {}, {}
    for c in HG38_DEV_CHROMS:
        if not out_p[c]:
            fin_p[c] = np.empty(0, dtype=np.int64)
            fin_s[c] = np.empty(0, dtype=np.int8)
        else:
            p_all = np.concatenate(out_p[c])
            s_all = np.concatenate(out_s[c])
            ord_i = np.argsort(p_all)
            fin_p[c] = p_all[ord_i]
            fin_s[c] = s_all[ord_i]
    return fin_p, fin_s


def _load_gencode_dev() -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    tss: dict[str, list[tuple[int, int]]] = {c: [] for c in HG38_DEV_CHROMS}
    tes: dict[str, list[tuple[int, int]]] = {c: [] for c in HG38_DEV_CHROMS}
    exons_by_tx: dict[tuple[str, str, int], list[tuple[int, int]]] = defaultdict(list)
    with gzip.open(GTF_PATH, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split("\t", 8)
            c = p[0]
            if c not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            attrs = p[8]
            if 'gene_type "protein_coding"' not in attrs and 'transcript_type "protein_coding"' not in attrs:
                continue
            s0 = int(p[3]) - 1
            e0 = int(p[4]) - 1
            st = 1 if p[6] == "+" else -1
            if feat == "transcript":
                if st > 0:
                    tss[c].append((s0, 1))
                    tes[c].append((e0, 1))
                else:
                    tss[c].append((e0, -1))
                    tes[c].append((s0, -1))
            else:
                k_i = attrs.find('transcript_id "')
                if k_i >= 0:
                    k_j = attrs.find('"', k_i + 15)
                    tx_id = attrs[k_i + 15 : k_j]
                    exons_by_tx[(c, tx_id, st)].append((s0, e0))

    ss5: dict[str, list[tuple[int, int]]] = {c: [] for c in HG38_DEV_CHROMS}
    ss3: dict[str, list[tuple[int, int]]] = {c: [] for c in HG38_DEV_CHROMS}
    for (c, _tx, st), exs in exons_by_tx.items():
        if len(exs) < 2:
            continue
        if st > 0:
            exs.sort(key=lambda x: x[0])
            for idx, (s0, e0) in enumerate(exs):
                if idx < len(exs) - 1:
                    ss5[c].append((e0 + 1, 1))
                if idx > 0:
                    ss3[c].append((s0, 1))
        else:
            exs.sort(key=lambda x: -x[0])
            for idx, (s0, e0) in enumerate(exs):
                if idx < len(exs) - 1:
                    ss5[c].append((s0 - 1, -1))
                if idx > 0:
                    ss3[c].append((e0, -1))

    out = {}
    for name, raw in [("TSS", tss), ("TES", tes), ("5SS", ss5), ("3SS", ss3)]:
        pos_d, str_d = {}, {}
        for c in HG38_DEV_CHROMS:
            seen = {}
            for p0, s0 in raw[c]:
                if p0 not in seen:
                    seen[p0] = s0
            if not seen:
                pos_d[c] = np.empty(0, dtype=np.int64)
                str_d[c] = np.empty(0, dtype=np.int8)
            else:
                ks = sorted(seen.keys())
                pos_d[c] = np.asarray(ks, dtype=np.int64)
                str_d[c] = np.asarray([seen[k] for k in ks], dtype=np.int8)
        out[name] = (pos_d, str_d)
    return out


def _stream_ee86275_ends_dev() -> dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]]:
    import subprocess
    regions = [
        ("chr1", "20000000-40000000"), ("chr3", "20000000-40000000"), ("chr5", "20000000-40000000"),
        ("chr7", "20000000-40000000"), ("chr9", "20000000-38000000"), ("chr11", "20000000-40000000"),
        ("chr13", "25000000-45000000"), ("chr15", "25000000-45000000"), ("chr17", "10000000-30000000"),
        ("chr19", "10000000-35000000"), ("chr22", "18000000-48000000"),
    ]
    def _one(args):
        c, rng_s = args
        if c not in HG38_DEV_SET:  # VERY FIRST GUARD
            return c, [], [], [], []
        out = subprocess.check_output([TABIX_BIN, EE86275_URL, f"{c}:{rng_s}"], cwd=TBI_CWD, text=True)
        si_p, si_s, mi_p, mi_s = [], [], [], []
        so_p, so_s, mo_p, mo_s = [], [], [], []
        i_s = i_m = 0
        for line in out.splitlines():
            p = line.split("\t")
            if p[0] not in HG38_DEV_SET:  # VERY FIRST GUARD
                continue
            if int(p[3]) < 30:
                continue
            s, e = int(p[1]), int(p[2])
            fl = e - s
            if 100 <= fl <= 150:
                i_s += 1
                if (i_s % 5) == 0:
                    # Inward (+1 at left s, -1 at right e-1) puts fragment body downstream (+);
                    # Outward (-1 at left s, +1 at right e-1) puts fragment body upstream (-).
                    si_p.extend([s, e - 1])
                    si_s.extend([1, -1])
                    so_p.extend([s, e - 1])
                    so_s.extend([-1, 1])
            elif 160 <= fl <= 175:
                i_m += 1
                if (i_m % 12) == 0:
                    mi_p.extend([s, e - 1])
                    mi_s.extend([1, -1])
                    mo_p.extend([s, e - 1])
                    mo_s.extend([-1, 1])
        return c, (si_p, si_s), (so_p, so_s), (mi_p, mi_s), (mo_p, mo_s)

    arms = {
        "cfDNA_Short_Inward": ({c: np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}, {c: np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}),
        "cfDNA_Short_Outward": ({c: np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}, {c: np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}),
        "cfDNA_Mono_Inward": ({c: np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}, {c: np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}),
        "cfDNA_Mono_Outward": ({c: np.empty(0, dtype=np.int64) for c in HG38_DEV_CHROMS}, {c: np.empty(0, dtype=np.int8) for c in HG38_DEV_CHROMS}),
    }
    with ThreadPoolExecutor(max_workers=6) as ex:
        for c, si, so, mi, mo in ex.map(_one, regions):
            if c not in HG38_DEV_SET:
                continue
            for key, (ps, ss) in zip(arms.keys(), [si, so, mi, mo]):
                if ps:
                    arr_p = np.asarray(ps, dtype=np.int64)
                    arr_s = np.asarray(ss, dtype=np.int8)
                    ord_i = np.argsort(arr_p)
                    arms[key][0][c] = arr_p[ord_i]
                    arms[key][1][c] = arr_s[ord_i]
    return arms


def _load_dm6_s2_dev() -> tuple[dict[str, str], dict[str, np.ndarray], dict[str, np.ndarray]]:
    seqs = {}
    cur = None
    keep = False
    buf = []
    with gzip.open(DM6_DIR / "dm6.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line[0] == ">":
                if cur is not None and keep:
                    seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                keep = cur in DM6_DEV_SET  # VERY FIRST GUARD
                buf = []
            elif keep:
                buf.append(line.strip().upper())
        if cur is not None and keep:
            seqs[cur] = "".join(buf)

    mz = np.load(DM6_DIR / "dm6_whole147_mask.npz")
    win501 = {c: corduroy.expand_win147_to_win501(mz[c].astype(np.uint8)) for c in DM6_DEV_CHROMS}
    dy = {c: [] for c in DM6_DEV_CHROMS}
    with open(DM6_DIR / "S2_nucleosome_map.bed", "rt", encoding="ascii") as fh:
        for line in fh:
            p = line.split("\t", 3)
            c = p[0]
            if c not in DM6_DEV_SET:  # VERY FIRST GUARD
                continue
            dy[c].append(int(p[1]))
    dy_arr = {c: np.unique(np.asarray(dy[c], dtype=np.int64)) for c in DM6_DEV_CHROMS}
    return seqs, win501, dy_arr


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t0 = time.time()
    tmpl_json = json.loads(TEMPLATE_PATH.read_text(encoding="utf-8"))
    tmpl = tmpl_json["template"]

    print("[Stage 2] Loading hg38 DEV sequences & masks...", flush=True)
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    win501_hg38 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    t_idx = time.time()
    hg38_idx = corduroy.TranslationalIndex(hg38_seqs, win501_hg38)
    print(f"  Built reusable hg38 DEV TranslationalIndex in {time.time() - t_idx:.1f}s", flush=True)
    valid_sites = {c: np.flatnonzero(win501_hg38[c]).astype(np.int64) for c in HG38_DEV_CHROMS}
    chrom_counts = np.array([valid_sites[c].size for c in HG38_DEV_CHROMS], dtype=np.float64)
    chrom_probs = chrom_counts / chrom_counts.sum()

    results: dict = {
        "meta": {"split": "DEV_ONLY", "template": str(TEMPLATE_PATH)},
        "A_nulls": {},
        "B_q1_q3_arms": {},
        "C_q2_oriented": {},
        "D_q4_shl_ladder": {},
    }

    # --- SECTION A: 200-Rep Real-Genome Null + Oracle-Fail ---
    print("\n[A] Running 200-rep real-genome DEV nulls (unstranded & stranded) + 50-rep use_twins=False oracle-fail...", flush=True)
    rng = np.random.default_rng(202612)
    def _sample_null(n_pts: int, stranded: bool):
        draws = rng.multinomial(n_pts, chrom_probs)
        ev, st = {}, {}
        for ci, c in enumerate(HG38_DEV_CHROMS):
            pool = valid_sites[c]
            k = int(draws[ci])
            if k == 0 or pool.size == 0:
                ev[c] = np.empty(0, dtype=np.int64)
                st[c] = np.empty(0, dtype=np.int8)
            else:
                pick = rng.choice(pool, size=min(k, pool.size), replace=False)
                pick.sort()
                ev[c] = pick
                if stranded:
                    st[c] = rng.choice(np.array([-1, 1], dtype=np.int8), size=pick.size)
        return ev, (st if stranded else None)

    for mode_name, stranded, use_twins, n_reps in [
        ("null_unstranded_200rep", False, True, 200),
        ("null_stranded_200rep", True, True, 200),
        ("oracle_unsubtracted_50rep", False, False, 50),
    ]:
        t_m = time.time()
        p_gc, p_pat, p_inc, p_coh, p_aatt, z_gc, z_inc = [], [], [], [], [], [], []
        n_q1_rot, n_q1_link, n_q1_null = 0, 0, 0
        for rep in range(n_reps):
            ev, st = _sample_null(15_000, stranded=stranded)
            r = hg38_idx.scan(
                ev, strands_by_c=st, template=tmpl,
                mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000,
                use_twins=use_twins, n_perm=199, n_boot=50, seed=10_000 + rep,
            )
            q1, q2 = r["q1"], r["q2"]
            p_gc.append(q1["delta_gc_core_minus_flank"]["p_two_sided"])
            p_pat.append(q1["delta_poly_at_core_minus_flank"]["p_two_sided"])
            p_inc.append(q1["delta_incoh_core_minus_flank"]["p_two_sided"])
            p_coh.append(q1["p_coh_core_minus_flank"]["p_two_sided"])
            p_aatt.append(q2["asym_aa_minus_tt_down_minus_up"]["p_two_sided"])
            z_gc.append(q1["delta_gc_core_minus_flank"]["z_score"])
            z_inc.append(q1["delta_incoh_core_minus_flank"]["z_score"])
            if q1["call"] == "CORE_ENRICHED_ROTATIONAL":
                n_q1_rot += 1
            elif q1["call"] == "LINKER_NFR_ENRICHED":
                n_q1_link += 1
            elif q1["call"] == "OCCUPANCY_AGNOSTIC_NULL":
                n_q1_null += 1
            if (rep + 1) % 50 == 0:
                print(f"  {mode_name}: rep {rep+1}/{n_reps} ({time.time() - t_m:.1f}s)", flush=True)
        fpr = lambda ps: float(np.mean(np.asarray(ps) <= 0.05))
        results["A_nulls"][mode_name] = {
            "n_reps": n_reps,
            "use_twins": use_twins,
            "stranded": stranded,
            "fpr_alpha05_gc_cmf": fpr(p_gc),
            "fpr_alpha05_poly_at_cmf": fpr(p_pat),
            "fpr_alpha05_incoh_cmf": fpr(p_inc),
            "fpr_alpha05_pcoh_cmf": fpr(p_coh),
            "fpr_alpha05_asym_aatt": fpr(p_aatt),
            "call_frac_rot_core": n_q1_rot / n_reps,
            "call_frac_linker_nfr": n_q1_link / n_reps,
            "call_frac_agnostic_null": n_q1_null / n_reps,
            "z_gc_mean_sd": [float(np.mean(z_gc)), float(np.std(z_gc))],
            "z_incoh_mean_sd": [float(np.mean(z_inc)), float(np.std(z_inc))],
            "runtime_sec": round(time.time() - t_m, 2),
        }
        print(f"  => {mode_name}: FPR gc={fpr(p_gc):.3f}, pat={fpr(p_pat):.3f}, incoh={fpr(p_inc):.3f}, pcoh={fpr(p_coh):.3f}, aatt={fpr(p_aatt):.3f}", flush=True)

    # --- SECTION B: Q1 & Q3 Battery ---
    print("\n[B] Loading hg38 DEV caches & running Q1/Q3 battery...", flush=True)
    t1_all = load_track1_somatic("DEV", hg38_seqs, win147_ok)
    t1_pos = {a: t1_all[a][0] for a in ["SBS7a", "SBS17b", "SBS5", "SBS2", "SBS13"]}
    del t1_all

    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_seqs, win147_ok)
    pfv_wt, _, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_nak, _, _ = load_track2_arm("PFV_InVitro_NakedDNA_hg38", "DEV", hg38_seqs, win147_ok)
    pfv_rq = _load_pfv_rq_dev(hg38_seqs, win147_ok)
    hiv_hela, _, _ = load_track2_arm("HIV1_HeLa_All_Matched", "DEV", hg38_seqs, win147_ok)
    hiv_293t, _, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_seqs, win147_ok)
    mlv_k562, _, _ = load_track2_arm("MLV_K562_WT", "DEV", hg38_seqs, win147_ok)
    uv_cell, _ = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_seqs, win147_ok)
    uv_nak, _ = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_seqs, win147_ok)

    gse296340 = _load_tsv_hg38_dev(DATA_DIR / "staged" / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz")
    gse36979 = _load_tsv_hg38_dev(DATA_DIR / "staged" / "human_gse36979_mnase_dev_dyads.tsv.gz")

    b_arms = [
        ("GSE296340_Chem_Dyad", gse296340, 1),
        ("GSE36979_MNase_Dyad", gse36979, 1),
        ("cfDNA_IH02_Mono_Mid", cf_mono, 1),
        ("UV_CPD_Cell", uv_cell, 1),
        ("UV_CPD_Naked", uv_nak, 1),
        ("SBS7a", t1_pos["SBS7a"], 1),
        ("SBS17b", t1_pos["SBS17b"], 1),
        ("SBS5", t1_pos["SBS5"], 1),
        ("SBS2", t1_pos["SBS2"], 1),
        ("SBS13", t1_pos["SBS13"], 1),
        ("PFV_WT", pfv_wt, 6),
        ("PFV_RQ", pfv_rq, 6),
        ("PFV_Naked", pfv_nak, 6),
        ("HIV1_HeLa", hiv_hela, 6),
        ("HIV1_293T", hiv_293t, 6),
        ("MLV_K562", mlv_k562, 6),
        ("cfDNA_IH02_Short_5p", cf_short, 6),
    ]
    for tf, fname in [
        ("CTCF_ENCODE", "CTCF_ENCFF769AUF.bed.gz"),
        ("SP1_ENCODE", "SP1_ENCFF858NWA.bed.gz"),
        ("NRF1_ENCODE", "NRF1_ENCFF259YUE.bed.gz"),
        ("REST_ENCODE", "REST_ENCFF126YZM.bed.gz"),
        ("YY1_ENCODE", "YY1_ENCFF044SHI.bed.gz"),
        ("FOXA1_ENCODE", "FOXA1_ENCFF055VNJ.bed.gz"),
        ("FOXA2_ENCODE", "FOXA2_ENCFF129HWV.bed.gz"),
        ("GATA1_ENCODE", "GATA1_ENCFF275SLV.bed.gz"),
    ]:
        b_arms.append((tf, _load_encode_narrowpeak_summits_dev(CHIP_DIR / fname), 12))

    for name, ev_d, mr in b_arms:
        r = hg38_idx.scan(
            ev_d, template=tmpl,
            mask_radius=mr, thin_bp=200, max_events=200_000, k_twins=8, d_min=600, d_max=2000,
            n_perm=1000, n_boot=300, seed=42,
        )
        results["B_q1_q3_arms"][name] = _summarize_scan(r)
        q1, q3 = r["q1"], r["q3"]
        print(
            f"  [B] {name:22s} mr={mr:2d} n={r['n_matched_pairs']:6d} | "
            f"Q1={q1['call']:30s} dGC={q1['delta_gc_core_minus_flank']['estimate']:+.4f} "
            f"dInc={q1['delta_incoh_core_minus_flank']['estimate']:+.2f}(p={q1['delta_incoh_core_minus_flank']['p_two_sided']:.3f}) "
            f"pCoh={q1['p_coh_core_minus_flank']['estimate']:+.4f}(p={q1['p_coh_core_minus_flank']['p_two_sided']:.3f}) | "
            f"Q3={q3['morphology_call']}",
            flush=True,
        )

    # dm6 S2 DEV dyads (separate small genome)
    dm6_seqs, dm6_win501, dm6_dy = _load_dm6_s2_dev()
    r_dm6 = corduroy.run_translational_scan(
        dm6_seqs, _cap_positions(dm6_dy, 200_000, seed=702), dm6_win501, template=tmpl,
        mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
    )
    results["B_q1_q3_arms"]["dm6_S2_Dyad_DEV"] = _summarize_scan(r_dm6)
    print(f"  [B] dm6_S2_Dyad_DEV       n={r_dm6['n_matched_pairs']:6d} | Q1={r_dm6['q1']['call']:30s} pCoh={r_dm6['q1']['p_coh_core_minus_flank']['estimate']:+.4f}", flush=True)
    del dm6_seqs, dm6_win501, dm6_dy

    # --- SECTION C: Q2 Oriented Dyad-Distance Battery ---
    print("\n[C] Running Q2 oriented dyad-distance battery...", flush=True)
    gse29_cap = _cap_positions(gse296340, 120_000, seed=801)
    rng_o = np.random.default_rng(802)
    for delta in [0, 40, 73, 120, -73]:
        ev_sh, st_sh = {}, {}
        for c in HG38_DEV_CHROMS:
            p = gse29_cap[c]
            s = rng_o.choice(np.array([-1, 1], dtype=np.int8), size=p.size)
            # Dyad sits at `p`; event anchor placed so strand-oriented downstream (+s * delta) reaches dyad at +delta:
            # pos_event = dyad - s * delta
            ev_sh[c] = p - s.astype(np.int64) * int(delta)
            st_sh[c] = s
        r_or = hg38_idx.scan(
            ev_sh, strands_by_c=st_sh, template=tmpl,
            mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
        )
        key = f"Oracle_GSE296340_delta_{delta:+d}"
        results["C_q2_oriented"][key] = _summarize_scan(r_or)
        q2 = r_or["q2"]
        print(
            f"  [C] {key:26s} d_coh={q2['d_hat_coh_bp']} (r={q2['d_hat_coh_r']:.3f}) "
            f"d_inc={q2['d_hat_incoh_bp']} (r={q2['d_hat_incoh_r']:.3f}) "
            f"d_gc={q2['d_hat_gc_bp']} (r={q2['d_hat_gc_r']:.3f}) comp={q2['d_hat_composite_bp']}",
            flush=True,
        )

    print("  Loading GENCODE v46 DEV features (TSS, TES, 5SS, 3SS)...", flush=True)
    gc_feats = _load_gencode_dev()
    for fname in ["TSS", "TES", "5SS", "3SS"]:
        pos_d, str_d = gc_feats[fname]
        r_gf = hg38_idx.scan(
            pos_d, strands_by_c=str_d, template=tmpl,
            mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
        )
        results["C_q2_oriented"][f"GENCODE_{fname}"] = _summarize_scan(r_gf)
        q2 = r_gf["q2"]
        print(
            f"  [C] GENCODE_{fname:18s} n={r_gf['n_matched_pairs']:5d} d_coh={q2['d_hat_coh_bp']} "
            f"d_inc={q2['d_hat_incoh_bp']} d_gc={q2['d_hat_gc_bp']} asym_aa_tt={q2['asym_aa_minus_tt_down_minus_up']['estimate']:+.4f}(p={q2['asym_aa_minus_tt_down_minus_up']['p_two_sided']:.3f})",
            flush=True,
        )

    for tf in ["CTCF", "FOXA1", "SP1", "NRF1"]:
        th, _, _, _ = load_unibind_tf_split(tf, "DEV", hg38_seqs, win147_ok)
        pos_d = {c: th[c][0] for c in HG38_DEV_CHROMS}
        str_d = {c: th[c][1] for c in HG38_DEV_CHROMS}
        r_tf = hg38_idx.scan(
            pos_d, strands_by_c=str_d, template=tmpl,
            mask_radius=12, thin_bp=200, max_events=150_000, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
        )
        results["C_q2_oriented"][f"UniBind_{tf}"] = _summarize_scan(r_tf)
        q2 = r_tf["q2"]
        print(
            f"  [C] UniBind_{tf:18s} n={r_tf['n_matched_pairs']:5d} d_coh={q2['d_hat_coh_bp']} "
            f"d_inc={q2['d_hat_incoh_bp']} d_gc={q2['d_hat_gc_bp']}",
            flush=True,
        )

    print("  Streaming EE86275 cfDNA DEV endpoints via tabix for inward/outward Q2 check...", flush=True)
    cf_ends = _stream_ee86275_ends_dev()
    for name, (pos_d, str_d) in cf_ends.items():
        r_cf = hg38_idx.scan(
            pos_d, strands_by_c=str_d, template=tmpl,
            mask_radius=6, thin_bp=200, max_events=150_000, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
        )
        results["C_q2_oriented"][name] = _summarize_scan(r_cf)
        q2 = r_cf["q2"]
        print(
            f"  [C] {name:26s} n={r_cf['n_matched_pairs']:5d} d_coh={q2['d_hat_coh_bp']} "
            f"d_inc={q2['d_hat_incoh_bp']} d_gc={q2['d_hat_gc_bp']}",
            flush=True,
        )

    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="DEV")
    for name, gz_name in [
        ("UV_CPD_Cell_Stranded", "GSE119249_CPDs_UV_cellular.bed.gz"),
        ("UV_CPD_Naked_Stranded", "GSE119249_CPDs_UV_naked.bed.gz"),
    ]:
        pos_d, str_d = _load_uv_stranded_dev(DATA_DIR / "tracks" / "track4" / gz_name, hg38_seqs, fast_lo)
        r_uv = hg38_idx.scan(
            pos_d, strands_by_c=str_d, template=tmpl,
            mask_radius=1, thin_bp=200, max_events=150_000, k_twins=8, d_min=600, d_max=2000, n_perm=1000, n_boot=300, seed=42,
        )
        results["C_q2_oriented"][name] = _summarize_scan(r_uv)
        q2 = r_uv["q2"]
        print(f"  [C] {name:26s} n={r_uv['n_matched_pairs']:5d} d_coh={q2['d_hat_coh_bp']} asym_aatt={q2['asym_aa_minus_tt_down_minus_up']['estimate']:+.4f}", flush=True)

    # --- SECTION D: Q4 Unoriented SHL ±s Identifiability Ladder ---
    print("\n[D] Running Q4 unoriented SHL ±s vs Gaussian jitter identifiability ladder...", flush=True)
    rng_s = np.random.default_rng(901)
    for s_val in [0.0, 10.0, 20.0, 36.5, 50.0, 70.0]:
        ev_shl = {}
        for c in HG38_DEV_CHROMS:
            p = gse29_cap[c]
            signs = rng_s.choice(np.array([-1, 1], dtype=np.int64), size=p.size)
            ev_shl[c] = p + np.round(signs * s_val).astype(np.int64)
        r_s = hg38_idx.scan(
            ev_shl, template=tmpl,
            mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000, n_perm=500, n_boot=200, seed=42,
        )
        results["D_q4_shl_ladder"][f"SHL_sym_pm_{s_val:g}bp"] = _summarize_scan(r_s)
        q4 = r_s["q4"]
        print(
            f"  [D] SHL ±{s_val:4.1f}bp | s_coh={q4['s_hat_coh_bp']} (r2={q4['r2_coh_best']:.3f}, s0={q4['r2_coh_s0']:.3f}) "
            f"| s_inc={q4['s_hat_incoh_bp']} (r2={q4['r2_incoh_best']:.3f}, s0={q4['r2_incoh_s0']:.3f}) "
            f"| s_gc={q4['s_hat_gc_bp']} (r2={q4['r2_gc_best']:.3f}) | twist={q4['twist_center_vs_outer_bp']:+.3f}bp",
            flush=True,
        )

    for sig in [0.0, 15.0, 35.0, 70.0]:
        ev_jit = {}
        for c in HG38_DEV_CHROMS:
            p = gse29_cap[c]
            jit = np.round(rng_s.normal(0.0, sig, size=p.size)).astype(np.int64) if sig > 0 else 0
            ev_jit[c] = p + jit
        r_j = hg38_idx.scan(
            ev_jit, template=tmpl,
            mask_radius=1, thin_bp=200, k_twins=8, d_min=600, d_max=2000, n_perm=500, n_boot=200, seed=42,
        )
        results["D_q4_shl_ladder"][f"Gauss_jitter_sig_{sig:g}bp"] = _summarize_scan(r_j)
        q4 = r_j["q4"]
        print(
            f"  [D] Jitter σ={sig:4.1f}bp | s_coh={q4['s_hat_coh_bp']} (r2={q4['r2_coh_best']:.3f}, s0={q4['r2_coh_s0']:.3f}) "
            f"| s_inc={q4['s_hat_incoh_bp']} (r2={q4['r2_incoh_best']:.3f}, s0={q4['r2_incoh_s0']:.3f}) "
            f"| s_gc={q4['s_hat_gc_bp']} (r2={q4['r2_gc_best']:.3f})",
            flush=True,
        )

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nDone! Saved {OUT_JSON} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
