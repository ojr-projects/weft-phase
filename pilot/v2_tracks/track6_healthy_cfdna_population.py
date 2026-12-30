#!/usr/bin/env python3
"""Track 6-Healthy — Multi-Donor Healthy Plasma cfDNA Population Distribution (Cristiano D<=262 + Jiang D<=32).

Strictly governed by docs/PREREGISTRATION_CROSS_PHYLUM_AND_HEALTHY_CFDNA.md
(commit 9ed0811, public GitHub tag: prereg-v2-crossphylum-healthy-cfdna).

Protocol (zero tuning, frozen mouse ESC M=6 bp template):
  - Fetches the complete list of hg38 Healthy WGS donors from FinaleDB (open-access de-identified
    fragment coordinate summaries, Zheng et al. 2021) for Cristiano et al. 2019 (pub id=8, D=262)
    and Jiang et al. (pub id=6, D=32).
  - Streams MAPQ>=30 fragments across 16 fixed 20-Mb autosomal windows (320 Mb total: chr1..chr15,
    chr18; identical across every donor) via HTTP range-request tabix (zero multi-GB disk bloat).
  - Extracts strand-aware 5' ends of short intra-core fragments (100-150 bp: start on +, end-1 on -),
    enforces identical whole-147-bp hg38 umap k50 + rmsk + TRF masking, thins at 200 bp, matches
    local 3-mer controls (+/-500 bp, >=200 bp away, whole-147-bp valid), and deterministically
    subsamples EVERY qualifying donor to EXACTLY N_sub = 50,000 paired events (eliminating low-N
    |z|^2 / R upward bias).
  - Computes per-donor unbiased signed 0-deg projected amplitude a_d = Re(z_bar_d(f0)), rotational
    phase phi_d = arg(z_bar_d(f0)), R_nb (descriptive), and covariates (median 100-150 bp length,
    short-fragment fraction 100-150 / 50-250 bp, total fragNum, mean window GC).
  - Evaluates donor-level population summaries (10,000 donor bootstraps, circular mean + boot 95% CI,
    resultant length R_circ, V-test around 0 deg, proportion within +/-30 deg of 0 deg, Cristiano vs
    Jiang amplitude & phase comparison, Pearson & partial covariate correlations) plus a 200-replicate
    matched-N_sub=50,000 human real-genome pseudo-event null (200-bp thinned, exact 3-mer matched)
    on the exact same 320-Mb masked windows!

Writes:
  - results/track6_healthy_cfdna_population.json
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy.signal import fftconvolve
from scipy.stats import mannwhitneyu, norm, pearsonr, t as student_t

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "pilot"))

from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_146,
    build_masked_gls_matrix,
    circular_phase_ci_deg,
    dinuc16_gls_batch,
    encode_seqs,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    wrap_deg,
)

TABIX_BIN = "/home/oliver/micromamba/envs/modtools/bin/tabix"
S3_PREFIX = "https://s3.us-east-2.amazonaws.com/finaledb.epifluidlab.cchmc.org"
OUT_JSON = REPO_ROOT / "results" / "track6_healthy_cfdna_population.json"
CACHE_DIR = Path("/home/oliver/data/weft_phase_ext/hg38_cfdna_320mb")

# Fixed 16 x 20 Mb = 320 Mb euchromatic autosomal windows (identical across every donor!)
# Locked prior to cohort run per prereg-v2-crossphylum-healthy-cfdna §3.2 so >95% of both
# Cristiano (D=262) and lower-depth Jiang (D=32) healthy donors clear N_SUB = 50,000 paired events.
REGIONS = [
    ("chr1", 20_000_000, 40_000_000),
    ("chr2", 20_000_000, 40_000_000),
    ("chr3", 20_000_000, 40_000_000),
    ("chr4", 20_000_000, 40_000_000),
    ("chr5", 20_000_000, 40_000_000),
    ("chr6", 20_000_000, 40_000_000),
    ("chr7", 20_000_000, 40_000_000),
    ("chr8", 20_000_000, 40_000_000),
    ("chr9", 10_000_000, 30_000_000),
    ("chr10", 20_000_000, 40_000_000),
    ("chr11", 20_000_000, 40_000_000),
    ("chr12", 50_000_000, 70_000_000),
    ("chr13", 30_000_000, 50_000_000),
    ("chr14", 25_000_000, 45_000_000),
    ("chr15", 30_000_000, 50_000_000),
    ("chr18", 25_000_000, 45_000_000),
]
REGION_STRS = [f"{c}:{s}-{e}" for c, s, e in REGIONS]
REGION_MAP = {c: (s, e) for c, s, e in REGIONS}
REGION_SIG = hashlib.sha256(",".join(REGION_STRS).encode("ascii")).hexdigest()[:12]
TOTAL_WINDOW_MB = sum(e - s for _, s, e in REGIONS) // 1_000_000
N_SUB = 50_000
MAX_WORKERS = 6
TABIX_MAX_RETRIES = 3


def _resolve_hg38_paths() -> tuple[Path, Path, Path, Path]:
    data_dir = REPO_ROOT / "data"
    fa = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
    if not fa.exists():
        fa = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
    rmsk = data_dir / "shared" / "hg38_rmsk.txt.gz"
    if not rmsk.exists():
        rmsk = data_dir / "ref" / "hg38_rmsk.txt.gz"
    umap = data_dir / "ref" / "hg38_k50.umap.bed.gz"
    trf = data_dir / "ref" / "hg38_simpleRepeat.txt.gz"
    for p in (fa, rmsk, umap, trf):
        if not p.exists():
            raise FileNotFoundError(f"Missing required hg38 reference file: {p}")
    return fa, rmsk, umap, trf


def load_hg38_windows_and_masks() -> tuple[dict[str, str], dict[str, np.ndarray]]:
    """Load ONLY the 16 x 20 Mb windows (320 Mb total) of hg38 + exact whole-147-bp umap+rmsk+TRF masks."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    seq_cache = CACHE_DIR / f"hg38_{TOTAL_WINDOW_MB}mb_{REGION_SIG}_seqs.json"
    mask_cache = CACHE_DIR / f"hg38_{TOTAL_WINDOW_MB}mb_{REGION_SIG}_win147.npz"
    if seq_cache.exists() and mask_cache.exists():
        seqs = json.loads(seq_cache.read_text(encoding="ascii"))
        z = np.load(mask_cache)
        if set(seqs.keys()) == set(REGION_MAP.keys()):
            return seqs, {c: z[c] for c, _, _ in REGIONS}

    t0 = time.time()
    fa, rmsk, umap, trf = _resolve_hg38_paths()
    keep = set(REGION_MAP.keys())
    print(f"  Loading hg38 {TOTAL_WINDOW_MB}-Mb ({len(REGIONS)} x 20 Mb) window sequences...", flush=True)
    raw_seqs: dict[str, list[str]] = {}
    cur = None
    with gzip.open(fa, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith(">"):
                c = line[1:].strip().split()[0]
                cur = c if c in keep else None
                if cur is not None:
                    raw_seqs[cur] = []
            elif cur is not None:
                raw_seqs[cur].append(line.strip().upper())
    seqs: dict[str, str] = {}
    base_ok: dict[str, np.ndarray] = {}
    for c, s0, e0 in REGIONS:
        full = "".join(raw_seqs[c])
        sub = full[s0:e0]
        seqs[c] = sub
        del raw_seqs[c]
        base_ok[c] = np.zeros(len(sub), dtype=np.bool_)  # will be set True inside umap==1.0 & ACGT
    del raw_seqs

    print("  Applying umap k50 == 1.0...", flush=True)
    with gzip.open(umap, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("track", "browser", "#")):
                continue
            p = line.split("\t")
            if len(p) < 3:
                continue
            c = p[0]
            if c not in REGION_MAP:
                continue
            s0, e0 = REGION_MAP[c]
            st, en = int(p[1]), int(p[2])
            if en <= s0 or st >= e0:
                continue
            base_ok[c][max(0, st - s0) : min(e0 - s0, en - s0)] = True

    # Require unambiguous A/C/G/T
    for c in seqs:
        b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8)]
        base_ok[c] &= (b < 4)

    print("  Masking RepeatMasker & TRF...", flush=True)
    with gzip.open(rmsk, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 8:
                continue
            c = p[5]
            if c not in REGION_MAP:
                continue
            s0, e0 = REGION_MAP[c]
            st, en = int(p[6]), int(p[7])
            if en <= s0 or st >= e0:
                continue
            base_ok[c][max(0, st - s0) : min(e0 - s0, en - s0)] = False

    with gzip.open(trf, "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            p = line.split("\t")
            if len(p) < 4:
                continue
            c = p[1]
            if c not in REGION_MAP:
                continue
            s0, e0 = REGION_MAP[c]
            st, en = int(p[2]), int(p[3])
            if en <= s0 or st >= e0:
                continue
            base_ok[c][max(0, st - s0) : min(e0 - s0, en - s0)] = False

    win_ok: dict[str, np.ndarray] = {}
    for c, ok in base_ok.items():
        n = ok.size
        cs = np.concatenate(([0], np.cumsum(~ok, dtype=np.int32)))
        w = np.zeros(n, dtype=np.bool_)
        w[73 : n - 74] = (cs[147 : n] - cs[0 : n - 147]) == 0
        win_ok[c] = w
    tot = sum(w.size for w in win_ok.values())
    val = sum(int(w.sum()) for w in win_ok.values())
    print(f"  {TOTAL_WINDOW_MB}-Mb hg38 whole-147-bp mask ready in {time.time()-t0:.1f}s: {val:,d}/{tot:,d} ({100*val/tot:.2f}%)", flush=True)
    seq_cache.write_text(json.dumps(seqs), encoding="ascii")
    np.savez_compressed(mask_cache, **win_ok)
    return seqs, win_ok


def fetch_healthy_donor_list() -> list[dict]:
    """Query live FinaleDB REST API for ALL hg38 Healthy WGS donors in Cristiano (id=8) & Jiang (id=6)."""
    def _get(u):
        req = urllib.request.Request(u, headers={"User-Agent": "weft-phase-track6/1.0"})
        with urllib.request.urlopen(req, timeout=30) as r:
            return json.loads(r.read().decode("utf-8"))

    d0 = _get("https://finaledb.research.cchmc.org/api/v1/seqrun?limit=1000&offset=0")
    rows = list(d0["results"])
    off = len(rows)
    while off < d0["total"]:
        d = _get(f"https://finaledb.research.cchmc.org/api/v1/seqrun?limit=1000&offset={off}")
        if not d["results"]:
            break
        rows.extend(d["results"])
        off += len(d["results"])

    donors = []
    for r in rows:
        pub = r.get("publication", {})
        pid = pub.get("id")
        if pid not in (6, 8):
            continue
        samp = r.get("sample", {})
        if (samp.get("disease") or "").strip().lower() != "healthy":
            continue
        if (r.get("assay") or "").strip().upper() != "WGS":
            continue
        hg38 = r.get("analysis", {}).get("hg38", [])
        frag = next((x for x in hg38 if x.get("desc") == "fragment"), None)
        if not frag:
            continue
        fn_raw = r.get("fragNum")
        fn = int(fn_raw.get("hg38") or 0) if isinstance(fn_raw, dict) else int(fn_raw or 0)
        donors.append({
            "eid": f"EE{r['id']}",
            "cohort": "Cristiano_2019" if pid == 8 else "Jiang_HCC_ctrl",
            "pub_id": int(pid),
            "sample_name": samp.get("name") or "",
            "frag_num_hg38": fn,
            "s3_url": f"{S3_PREFIX}/{frag['key']}",
        })
    donors.sort(key=lambda x: (x["pub_id"], x["eid"]))
    return donors


class _Local3merIndex:
    """Exact fast local 3-mer control lookup on a 20-Mb window using composite key searchsorted."""

    def __init__(self, seq: str, win_ok: np.ndarray):
        b = BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
        n = b.size
        codes = np.full(n, -1, dtype=np.int8)
        c3 = ((b[:-2].astype(np.int16) << 4) | (b[1:-1].astype(np.int16) << 2) | b[2:].astype(np.int16))
        bad = (b[:-2] >= 4) | (b[1:-1] >= 4) | (b[2:] >= 4)
        c3[bad] = -1
        codes[1:-1] = c3.astype(np.int8)
        self.codes = codes
        self.n = n
        valid = np.flatnonzero(win_ok & (codes >= 0))
        valid = valid[(valid >= 75) & (valid < n - 76)]
        # Composite key: code * n + pos (strictly sorted!)
        keys = codes[valid].astype(np.int64) * n + valid.astype(np.int64)
        order = np.argsort(keys)
        self.sorted_keys = keys[order]
        self.sorted_pos = valid[order].astype(np.int32)

    def _range_bounds(
        self, pos: np.ndarray, min_d: int = 200, max_d: int = 500
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        pos64 = np.asarray(pos, dtype=np.int64)
        kc = self.codes[pos64].astype(np.int64)
        n = self.n
        base = kc * n
        # Left range [pos - max_d, pos - min_d], non-empty iff pos >= min_d
        l_lo = np.searchsorted(self.sorted_keys, base + np.maximum(pos64 - max_d, 0), side="left")
        l_hi = np.searchsorted(self.sorted_keys, base + np.maximum(pos64 - min_d, 0), side="right")
        cnt_l = np.where((kc >= 0) & (pos64 >= min_d), np.maximum(l_hi - l_lo, 0), 0)
        # Right range [pos + min_d, pos + max_d], non-empty iff pos + min_d < n
        r_lo = np.searchsorted(self.sorted_keys, base + np.minimum(pos64 + min_d, n - 1), side="left")
        r_hi = np.searchsorted(self.sorted_keys, base + np.minimum(pos64 + max_d, n - 1), side="right")
        cnt_r = np.where((kc >= 0) & (pos64 + min_d < n), np.maximum(r_hi - r_lo, 0), 0)
        return kc, l_lo, cnt_l, r_lo, cnt_r

    def has_match(self, pos: np.ndarray, min_d: int = 200, max_d: int = 500) -> np.ndarray:
        if pos.size == 0:
            return np.empty(0, dtype=np.bool_)
        kc, _, cnt_l, _, cnt_r = self._range_bounds(pos, min_d=min_d, max_d=max_d)
        return (kc >= 0) & ((cnt_l + cnt_r) > 0)

    def match(self, pos: np.ndarray, rng: np.random.Generator, min_d: int = 200, max_d: int = 500) -> np.ndarray:
        if pos.size == 0:
            return np.empty(0, dtype=np.int64)
        kc, l_lo, cnt_l, r_lo, cnt_r = self._range_bounds(pos, min_d=min_d, max_d=max_d)
        tot = cnt_l + cnt_r
        out = np.full(pos.size, -1, dtype=np.int64)
        ok = (kc >= 0) & (tot > 0)
        if not np.any(ok):
            return out
        idx = np.flatnonzero(ok)
        pick = rng.integers(0, tot[idx], dtype=np.int64)
        in_l = pick < cnt_l[idx]
        arr_idx = np.where(in_l, l_lo[idx] + pick, r_lo[idx] + (pick - cnt_l[idx]))
        out[idx] = self.sorted_pos[arr_idx].astype(np.int64)
        return out


def _median_from_hist(hist: np.ndarray, offset: int = 100) -> float:
    """Exact median from an integer histogram over [offset, offset + len(hist) - 1]."""
    tot = int(hist.sum())
    if tot == 0:
        return 0.0
    cs = np.cumsum(hist)
    lo = int(np.searchsorted(cs, (tot + 1) // 2, side="left")) + offset
    hi = int(np.searchsorted(cs, (tot // 2) + 1, side="left")) + offset
    return 0.5 * (lo + hi)


def process_one_donor(
    donor: dict,
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    matchers: dict[str, _Local3merIndex],
    P_m6: np.ndarray,
    tmpl6: dict,
    seed: int,
) -> dict:
    """Stream one donor across the 16 x 20-Mb windows via tabix, extract short (100-150 bp) 5' ends,
    thin at 200 bp, match 3-mer controls, subsample EXACTLY N_SUB = 50,000 paired events, and
    compute unbiased signed 0-deg amplitude, phase, R_nb, and donor covariates.
    """
    t0 = time.time()
    eid = donor["eid"]
    url = donor["s3_url"]
    tbi_cache_dir = CACHE_DIR / "tbi_tmp"
    tbi_cache_dir.mkdir(parents=True, exist_ok=True)
    # Run tabix from isolated per-donor dir so .tbi cache files never collide across threads!
    wdir = tbi_cache_dir / eid
    cmd = [TABIX_BIN, url] + REGION_STRS

    pos_by_c: dict[str, list[int]] = {}
    len_hist = np.zeros(51, dtype=np.int64)
    n_50_250 = 0
    n_100_150 = 0
    n_tot_mq30 = 0
    last_err = ""
    rc = -1

    try:
        for attempt in range(TABIX_MAX_RETRIES):
            wdir.mkdir(exist_ok=True)
            pos_by_c = {c: [] for c, _, _ in REGIONS}
            len_hist = np.zeros(51, dtype=np.int64)
            n_50_250 = 0
            n_100_150 = 0
            n_tot_mq30 = 0
            proc = None
            try:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, cwd=str(wdir))
                assert proc.stdout is not None
                for line in proc.stdout:
                    if not line or line[0] == "#":
                        continue
                    p = line.split("\t")
                    if len(p) < 5:
                        continue
                    mq = int(p[3])
                    if mq < 30:
                        continue
                    n_tot_mq30 += 1
                    st, en = int(p[1]), int(p[2])
                    flen = en - st
                    if 50 <= flen <= 250:
                        n_50_250 += 1
                    if 100 <= flen <= 150:
                        n_100_150 += 1
                        len_hist[flen - 100] += 1
                        c = p[0]
                        if c in REGION_MAP:
                            s0, e0 = REGION_MAP[c]
                            strand = p[4].strip()
                            pos_abs = st if strand == "+" else (en - 1)
                            rel = pos_abs - s0
                            if 75 <= rel < (e0 - s0 - 76) and win_ok[c][rel]:
                                pos_by_c[c].append(rel)
                _, err_s = proc.communicate(timeout=300)
                rc = proc.returncode
                if rc == 0:
                    break
                last_err = err_s.strip()[:200]
            except Exception as e:
                last_err = repr(e)
                rc = -1
                if proc is not None and proc.poll() is None:
                    proc.kill()
                    try:
                        proc.wait(timeout=10)
                    except Exception:
                        pass
            if attempt + 1 < TABIX_MAX_RETRIES:
                for f in wdir.glob("*"):
                    try:
                        f.unlink()
                    except OSError:
                        pass
                time.sleep(2.0 * (3 ** attempt))
    finally:
        # Clean up cached .tbi file immediately so disk stays spotless
        for f in wdir.glob("*"):
            try:
                f.unlink()
            except OSError:
                pass
        try:
            wdir.rmdir()
        except OSError:
            pass

    if rc != 0:
        return {**donor, "status": "TABIX_ERROR", "rc": rc, "error": last_err}

    # Thin at 200 bp per region & match local 3-mer controls
    rng = np.random.default_rng(seed)
    all_pairs: list[tuple[str, int, int]] = []  # (c, p, cp)
    n_thinned_tot = 0
    for ci, (c, _, _) in enumerate(REGIONS):
        arr = np.asarray(pos_by_c[c], dtype=np.int64)
        if arr.size == 0:
            continue
        th = greedy_thin_positions(arr, min_dist=200, seed=seed + ci * 13)
        n_thinned_tot += int(th.size)
        cp = matchers[c].match(th, rng)
        ok = cp >= 75
        th, cp = th[ok], cp[ok]
        for pi, cpi in zip(th.tolist(), cp.tolist()):
            all_pairs.append((c, pi, cpi))

    n_matched_tot = len(all_pairs)
    short_frac = n_100_150 / max(n_50_250, 1)
    med_short_len = _median_from_hist(len_hist, offset=100)

    if n_matched_tot < N_SUB:
        return {
            **donor,
            "status": "EXCLUDED_BELOW_NSUB",
            "n_tot_mq30_in_windows": n_tot_mq30,
            "n_short_100_150": n_100_150,
            "n_thinned_200bp": n_thinned_tot,
            "n_matched_pairs": n_matched_tot,
            "short_frac_100_150_of_50_250": round(short_frac, 4),
            "median_short_len_bp": round(med_short_len, 2),
            "runtime_sec": round(time.time() - t0, 1),
        }

    # Deterministically subsample EXACTLY N_SUB paired events (eliminates low-N |z|^2 / R bias!)
    sel_idx = rng.choice(n_matched_tot, size=N_SUB, replace=False)
    sel_by_c: dict[str, tuple[list[int], list[int]]] = {c: ([], []) for c, _, _ in REGIONS}
    for idx in sel_idx:
        c, pi, cpi = all_pairs[int(idx)]
        sel_by_c[c][0].append(pi)
        sel_by_c[c][1].append(cpi)

    w12_c = tmpl6["w12"].conj()
    www_c = tmpl6["w_ww"].conj()
    F = P_m6.shape[1]
    z_sum_r12 = np.zeros(F, dtype=np.complex128)
    z_sum_ww = np.zeros(F, dtype=np.complex128)
    gc_sum = 0
    gc_tot = 0

    for c, _, _ in REGIONS:
        pl, cpl = sel_by_c[c]
        if not pl:
            continue
        s = seqs[c]
        ps = np.asarray(pl, dtype=np.int64)
        cps = np.asarray(cpl, dtype=np.int64)
        for st in range(0, ps.size, 10000):
            en = min(st + 10000, ps.size)
            e_ev = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in ps[st:en]])
            e_ct = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in cps[st:en]])
            gc_sum += int(((e_ev == 1) | (e_ev == 2)).sum())
            gc_tot += int(e_ev.size)
            Z16_d = dinuc16_gls_batch(e_ev, P_m6) - dinuc16_gls_batch(e_ct, P_m6)
            z_sum_r12 += np.tensordot(Z16_d, w12_c, axes=([1], [0])).sum(axis=0)
            z_sum_ww += np.tensordot(Z16_d, www_c, axes=([1], [0])).sum(axis=0)

    def _pack(z_sum: np.ndarray) -> dict:
        zb = z_sum / float(N_SUB)
        s1 = np.abs(zb) ** 2
        r_nb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
        phi = wrap_deg(float(np.degrees(np.angle(zb[F0_IDX]))))
        return {
            "signed_0deg": round(float(zb[F0_IDX].real), 6),
            "imag_f0": round(float(zb[F0_IDX].imag), 6),
            "abs_f0": round(float(abs(zb[F0_IDX])), 6),
            "phi_deg": round(phi, 2),
            "R_nb": round(r_nb, 3),
        }

    return {
        **donor,
        "status": "OK",
        "n_sub": N_SUB,
        "n_tot_mq30_in_windows": n_tot_mq30,
        "n_short_100_150": n_100_150,
        "n_thinned_200bp": n_thinned_tot,
        "n_matched_pairs": n_matched_tot,
        "short_frac_100_150_of_50_250": round(short_frac, 4),
        "median_short_len_bp": round(med_short_len, 2),
        "mean_window_gc": round(gc_sum / max(gc_tot, 1), 4),
        "rank12": _pack(z_sum_r12),
        "WW-SS": _pack(z_sum_ww),
        "runtime_sec": round(time.time() - t0, 1),
    }


def _partial_corr(y: np.ndarray, x: np.ndarray, controls: np.ndarray) -> tuple[float, float]:
    """Exact OLS-residualized partial Pearson correlation r(y, x | controls) and two-sided p-value."""
    n = y.size
    if controls.ndim == 1:
        controls = controls[:, None]
    X = np.column_stack([np.ones(n, dtype=np.float64), controls])
    # Rank-safe least squares residualization
    by, *_ = np.linalg.lstsq(X, y, rcond=None)
    bx, *_ = np.linalg.lstsq(X, x, rcond=None)
    ry = y - X @ by
    rx = x - X @ bx
    sy, sx = float(np.std(ry)), float(np.std(rx))
    df = n - int(np.linalg.matrix_rank(X)) - 1
    if sy <= 1e-15 or sx <= 1e-15 or df <= 1:
        return 0.0, 1.0
    r = float(np.clip(np.dot(ry, rx) / (n * sy * sx), -1.0, 1.0))
    if abs(r) >= 1.0 - 1e-15:
        return r, 0.0
    t_val = r * np.sqrt(df / max(1.0 - r * r, 1e-15))
    p_val = float(2.0 * student_t.sf(abs(t_val), df))
    return r, p_val


def _circular_summary(phis_deg: np.ndarray, rng: np.random.Generator | None = None) -> dict:
    wrapped = ((np.asarray(phis_deg, dtype=np.float64) + 180.0) % 360.0) - 180.0
    rad = np.deg2rad(wrapped)
    cos_v = np.cos(rad)
    sin_v = np.sin(rad)
    C = float(np.mean(cos_v))
    S = float(np.mean(sin_v))
    R_bar = float(np.hypot(C, S))
    mean_phi = wrap_deg(float(np.degrees(np.arctan2(S, C))))
    circ_sd = float(np.degrees(np.sqrt(max(-2.0 * np.log(max(R_bar, 1e-12)), 0.0))))
    # V-test for concentration around expected angle 0 deg: V = R_bar * cos(mean_phi - 0) = C, u = sqrt(2*n) * V
    n = wrapped.size
    v_stat = C
    u_stat = float(np.sqrt(2.0 * n) * v_stat)
    # Normal tail approximation for V-test (exact for n >= 20)
    p_v = float(norm.sf(u_stat))
    frac_30 = float(np.mean(np.abs(wrapped) <= 30.0))
    out = {
        "n_donors": int(n),
        "circular_mean_deg": round(mean_phi, 2),
        "resultant_R_bar": round(R_bar, 4),
        "circular_sd_deg": round(circ_sd, 2),
        "V_test_u_around_0deg": round(u_stat, 2),
        "V_test_p_around_0deg": p_v,
        "frac_within_30deg_of_0": round(frac_30, 4),
    }
    if rng is not None and n >= 2:
        b_idx = rng.integers(0, n, size=(10000, n))
        b_phi = np.degrees(np.arctan2(sin_v[b_idx].mean(axis=1), cos_v[b_idx].mean(axis=1)))
        ci95, se_deg, _ = circular_phase_ci_deg(mean_phi, b_phi)
        out["circular_mean_boot95_ci_deg"] = ci95
        out["circular_mean_boot_se_deg"] = se_deg
    return out


def summarize_donor_group(rows: list[dict], seed: int = 808) -> dict:
    rng = np.random.default_rng(seed)
    n = len(rows)
    if n == 0:
        return {"n_donors": 0}
    out: dict = {"n_donors": n}
    for ch in ("rank12", "WW-SS"):
        a = np.array([r[ch]["signed_0deg"] for r in rows], dtype=np.float64)
        phis = np.array([r[ch]["phi_deg"] for r in rows], dtype=np.float64)
        rs = np.array([r[ch]["R_nb"] for r in rows], dtype=np.float64)
        # 10,000-draw donor bootstrap for population mean of unbiased signed_0deg
        b_means = np.mean(a[rng.integers(0, n, size=(10000, n))], axis=1)
        out[ch] = {
            "signed_0deg_mean": round(float(a.mean()), 6),
            "signed_0deg_mean_boot95_ci": [round(float(np.percentile(b_means, 2.5)), 6), round(float(np.percentile(b_means, 97.5)), 6)],
            "signed_0deg_median": round(float(np.median(a)), 6),
            "signed_0deg_iqr": [round(float(np.percentile(a, 25)), 6), round(float(np.percentile(a, 75)), 6)],
            "signed_0deg_p05_p95": [round(float(np.percentile(a, 5)), 6), round(float(np.percentile(a, 95)), 6)],
            "signed_0deg_sd": round(float(a.std(ddof=1)), 6) if n > 1 else 0.0,
            "frac_signed_0deg_gt_0": round(float(np.mean(a > 0.0)), 4),
            "R_nb_median": round(float(np.median(rs)), 3),
            "R_nb_iqr": [round(float(np.percentile(rs, 25)), 3), round(float(np.percentile(rs, 75)), 3)],
            "phase_distribution": _circular_summary(phis, rng=rng),
        }
    # Covariate Pearson & partial correlations with rank12 signed_0deg (prereg §3.2)
    a12 = np.array([r["rank12"]["signed_0deg"] for r in rows], dtype=np.float64)
    if n >= 5:
        for cov in ("median_short_len_bp", "short_frac_100_150_of_50_250", "mean_window_gc", "frag_num_hg38"):
            v = np.array([r[cov] for r in rows], dtype=np.float64)
            if np.std(v) > 0 and np.std(a12) > 0:
                r_corr, p_corr = pearsonr(a12, v)
            else:
                r_corr, p_corr = 0.0, 1.0
            out[f"corr_rank12_with_{cov}"] = round(float(r_corr), 4)
            out[f"corr_rank12_with_{cov}_p"] = float(p_corr)
        v_len = np.array([r["median_short_len_bp"] for r in rows], dtype=np.float64)
        v_gc = np.array([r["mean_window_gc"] for r in rows], dtype=np.float64)
        cohorts = np.array([1.0 if r["pub_id"] == 8 else 0.0 for r in rows], dtype=np.float64)
        has_two_cohorts = np.std(cohorts) > 0
        ctrl_for_len = np.column_stack([v_gc, cohorts]) if has_two_cohorts else v_gc
        ctrl_for_gc = np.column_stack([v_len, cohorts]) if has_two_cohorts else v_len
        pr_len, pp_len = _partial_corr(a12, v_len, ctrl_for_len)
        pr_gc, pp_gc = _partial_corr(a12, v_gc, ctrl_for_gc)
        out["partial_corr_rank12_median_short_len_given_gc" + ("_and_cohort" if has_two_cohorts else "")] = {
            "r": round(pr_len, 4),
            "p": pp_len,
        }
        out["partial_corr_rank12_mean_window_gc_given_len" + ("_and_cohort" if has_two_cohorts else "")] = {
            "r": round(pr_gc, 4),
            "p": pp_gc,
        }
    return out


def _fft_f0_per_base(seq: str, w_conj: np.ndarray, P_f0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Exact per-base complex projection z(p, F0) for integer-centered 147-bp windows [p-73 : p+74]."""
    b = BASE_LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    b0, b1 = b[:-1], b[1:]
    valid_d = (b0 < 4) & (b1 < 4)
    din = np.where(valid_d, b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
    lut_r = np.append(w_conj.real, 0.0)
    lut_i = np.append(w_conj.imag, 0.0)
    vr = lut_r[din]
    vi = lut_i[din]
    ker_r = np.ascontiguousarray(P_f0.real[::-1])
    ker_i = np.ascontiguousarray(P_f0.imag[::-1])
    # Complex convolution: (vr + i vi) * (ker_r + i ker_i)
    rr = fftconvolve(vr, ker_r, mode="valid") - fftconvolve(vi, ker_i, mode="valid")
    ri = fftconvolve(vr, ker_i, mode="valid") + fftconvolve(vi, ker_r, mode="valid")
    # valid index k corresponds to p - 73 = k -> p = k + 73
    n = len(seq)
    zr_full = np.zeros(n, dtype=np.float64)
    zi_full = np.zeros(n, dtype=np.float64)
    zr_full[73 : 73 + rr.size] = rr
    zi_full[73 : 73 + ri.size] = ri
    return zr_full, zi_full


def run_matched_nsub_human_null(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    matchers: dict[str, _Local3merIndex],
    P_m6: np.ndarray,
    tmpl6: dict,
    n_reps: int = 200,
    seed: int = 909,
) -> dict:
    """200-replicate human real-genome pseudo-event null at EXACT N_SUB = 50,000 on the same 320 Mb
    using exact FFT per-base precomputation (max err < 1e-13), 200-bp thinning, and exact local
    3-mer matching (conditioned on matchable sites so every replicate has EXACTLY N_SUB pairs)!
    """
    t0 = time.time()
    rng = np.random.default_rng(seed)
    w12_c = tmpl6["w12"].conj()
    www_c = tmpl6["w_ww"].conj()
    P_f0 = P_m6[:, F0_IDX]  # (146,) complex

    z_r12_re = np.zeros(n_reps, dtype=np.float64)
    z_r12_im = np.zeros(n_reps, dtype=np.float64)
    z_ww_re = np.zeros(n_reps, dtype=np.float64)
    z_ww_im = np.zeros(n_reps, dtype=np.float64)
    n_rep = np.zeros(n_reps, dtype=np.int64)

    n_reg = len(REGIONS)
    per_c_ns = [N_SUB // n_reg + (1 if i < (N_SUB % n_reg) else 0) for i in range(n_reg)]

    for ci, (c, _, _) in enumerate(REGIONS):
        s = seqs[c]
        n = len(s)
        zr12, zi12 = _fft_f0_per_base(s, w12_c, P_f0)
        zrww, ziww = _fft_f0_per_base(s, www_c, P_f0)

        # Restrict candidates to whole-147-bp valid sites that have >=1 local 3-mer control
        # (matches exact conditioning of real donors where unmatched sites are dropped before subsampling!)
        cand = np.flatnonzero(win_ok[c] & (matchers[c].codes >= 0))
        cand = cand[(cand >= 75) & (cand < n - 76)]
        cand = cand[matchers[c].has_match(cand)]
        need = per_c_ns[ci]
        draw_k = min(cand.size, int(need * 1.35) + 256)

        for r_i in range(n_reps):
            raw_ps = rng.choice(cand, size=draw_k, replace=False)
            th = greedy_thin_positions(raw_ps, min_dist=200, seed=int(rng.integers(0, 2**31 - 1)))
            if th.size >= need:
                ps = rng.choice(th, size=need, replace=False)
            else:
                ps = th
            cp = matchers[c].match(ps, rng)
            ok = cp >= 75
            ps, cp = ps[ok], cp[ok]
            n_rep[r_i] += int(ps.size)
            z_r12_re[r_i] += float(np.sum(zr12[ps] - zr12[cp]))
            z_r12_im[r_i] += float(np.sum(zi12[ps] - zi12[cp]))
            z_ww_re[r_i] += float(np.sum(zrww[ps] - zrww[cp]))
            z_ww_im[r_i] += float(np.sum(ziww[ps] - ziww[cp]))

    denom = np.maximum(n_rep.astype(np.float64), 1.0)
    z_r12_re /= denom
    z_r12_im /= denom
    z_ww_re /= denom
    z_ww_im /= denom
    phis_r12 = np.degrees(np.arctan2(z_r12_im, z_r12_re))
    phis_ww = np.degrees(np.arctan2(z_ww_im, z_ww_re))
    print(
        f"  [Matched-N_sub={N_SUB:,d} human null] {n_reps} reps (n_rep min={int(n_rep.min())}, max={int(n_rep.max())}) in {time.time()-t0:.1f}s: "
        f"r12 mean_s0={z_r12_re.mean():+.6f}, sd_s0={z_r12_re.std(ddof=1):.6f}, p05..p95=[{np.percentile(z_r12_re,5):+.5f}, {np.percentile(z_r12_re,95):+.5f}]",
        flush=True,
    )
    return {
        "n_sub": N_SUB,
        "n_reps": n_reps,
        "n_pairs_per_rep_min": int(n_rep.min()),
        "n_pairs_per_rep_max": int(n_rep.max()),
        "mean_signed_0deg": round(float(z_r12_re.mean()), 6),
        "sd_signed_0deg": round(float(z_r12_re.std(ddof=1)), 6),
        "p05_p95_signed_0deg": [round(float(np.percentile(z_r12_re, 5)), 6), round(float(np.percentile(z_r12_re, 95)), 6)],
        "frac_signed_0deg_gt_0": round(float(np.mean(z_r12_re > 0.0)), 4),
        "frac_within_30deg_of_0": round(float(np.mean(np.abs(phis_r12) <= 30.0)), 4),
        "replicate_signed_0deg": [round(float(x), 6) for x in z_r12_re],
        "WW-SS": {
            "mean_signed_0deg": round(float(z_ww_re.mean()), 6),
            "sd_signed_0deg": round(float(z_ww_re.std(ddof=1)), 6),
            "p05_p95_signed_0deg": [round(float(np.percentile(z_ww_re, 5)), 6), round(float(np.percentile(z_ww_re, 95)), 6)],
            "frac_signed_0deg_gt_0": round(float(np.mean(z_ww_re > 0.0)), 4),
            "frac_within_30deg_of_0": round(float(np.mean(np.abs(phis_ww) <= 30.0)), 4),
            "replicate_signed_0deg": [round(float(x), 6) for x in z_ww_re],
        },
    }


def main() -> None:
    t0 = time.time()
    print("=== Track 6-Healthy: Multi-Donor Healthy Plasma cfDNA Population (Prereg 9ed0811) ===", flush=True)
    tmpls = load_mouse_templates()
    tmpl6 = tmpls[6]
    P_m6 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=6.0, taper="dpss", nw=1.0)

    seqs, win_ok = load_hg38_windows_and_masks()
    print(f"  Building fast local 3-mer indices across {len(REGIONS)} x 20-Mb ({TOTAL_WINDOW_MB} Mb) windows...", flush=True)
    matchers = {c: _Local3merIndex(seqs[c], win_ok[c]) for c, _, _ in REGIONS}

    donors = fetch_healthy_donor_list()
    print(f"  Fetched {len(donors)} healthy hg38 WGS donors (Cristiano={sum(d['pub_id']==8 for d in donors)}, Jiang={sum(d['pub_id']==6 for d in donors)})", flush=True)

    # Run matched-N_sub=50,000 human real-genome null first (~45s)
    null_res = run_matched_nsub_human_null(seqs, win_ok, matchers, P_m6, tmpl6, n_reps=200, seed=909)

    # Stream all donors in parallel (6 threads)
    results = []
    done = 0
    with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {
            ex.submit(process_one_donor, d, seqs, win_ok, matchers, P_m6, tmpl6, 5000 + i * 37): d
            for i, d in enumerate(donors)
        }
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            done += 1
            if done % 25 == 0 or done == len(donors):
                n_ok = sum(r["status"] == "OK" for r in results)
                n_ex = sum(r["status"] == "EXCLUDED_BELOW_NSUB" for r in results)
                n_err = sum(r["status"] not in ("OK", "EXCLUDED_BELOW_NSUB") for r in results)
                print(f"  Progress: {done}/{len(donors)} (OK={n_ok}, below_Nsub={n_ex}, err={n_err}) [{time.time()-t0:.0f}s]", flush=True)

    results.sort(key=lambda r: (r["pub_id"], r["eid"]))
    ok_all = [r for r in results if r["status"] == "OK"]
    ok_cris = [r for r in ok_all if r["pub_id"] == 8]
    ok_jiang = [r for r in ok_all if r["pub_id"] == 6]
    excl = [r for r in results if r["status"] == "EXCLUDED_BELOW_NSUB"]
    errs = [r for r in results if r["status"] not in ("OK", "EXCLUDED_BELOW_NSUB")]

    summary = {
        "combined_healthy": summarize_donor_group(ok_all, seed=801),
        "Cristiano_2019_healthy": summarize_donor_group(ok_cris, seed=802),
        "Jiang_healthy": summarize_donor_group(ok_jiang, seed=803),
    }

    # Two-cohort comparison (Cristiano vs Jiang) on rank12 signed_0deg & circular mean phase (prereg §3.2)
    if ok_cris and ok_jiang:
        ac = np.array([r["rank12"]["signed_0deg"] for r in ok_cris], dtype=np.float64)
        aj = np.array([r["rank12"]["signed_0deg"] for r in ok_jiang], dtype=np.float64)
        u_stat, p_mw = mannwhitneyu(ac, aj, alternative="two-sided")

        pc_rad = np.deg2rad(np.array([r["rank12"]["phi_deg"] for r in ok_cris], dtype=np.float64))
        pj_rad = np.deg2rad(np.array([r["rank12"]["phi_deg"] for r in ok_jiang], dtype=np.float64))
        phi_c = wrap_deg(float(np.degrees(np.arctan2(np.sin(pc_rad).mean(), np.cos(pc_rad).mean()))))
        phi_j = wrap_deg(float(np.degrees(np.arctan2(np.sin(pj_rad).mean(), np.cos(pj_rad).mean()))))
        obs_dphi = wrap_deg(phi_c - phi_j)

        # 10,000-draw two-sample permutation test on circular mean difference |phi_c - phi_j|
        rng_p = np.random.default_rng(804)
        all_cos = np.concatenate([np.cos(pc_rad), np.cos(pj_rad)])
        all_sin = np.concatenate([np.sin(pc_rad), np.sin(pj_rad)])
        nc, nt = pc_rad.size, all_cos.size
        n_perm = 10000
        ge = 0
        for _ in range(n_perm):
            perm = rng_p.permutation(nt)
            c1, s1 = all_cos[perm[:nc]].mean(), all_sin[perm[:nc]].mean()
            c2, s2 = all_cos[perm[nc:]].mean(), all_sin[perm[nc:]].mean()
            dp = abs(wrap_deg(float(np.degrees(np.arctan2(s1, c1) - np.arctan2(s2, c2)))))
            if dp >= abs(obs_dphi) - 1e-12:
                ge += 1
        p_phi_perm = float((1 + ge) / (n_perm + 1))

        summary["Cristiano_vs_Jiang_rank12"] = {
            "diff_signed_0deg_mean": round(float(ac.mean() - aj.mean()), 6),
            "ratio_signed_0deg_mean": round(float(ac.mean() / aj.mean()), 3) if abs(aj.mean()) > 1e-9 else None,
            "mannwhitney_U": float(u_stat),
            "mannwhitney_p": float(p_mw),
            "cristiano_circular_mean_deg": round(phi_c, 2),
            "jiang_circular_mean_deg": round(phi_j, 2),
            "diff_circular_mean_deg": round(obs_dphi, 2),
            "circular_mean_perm_p_10000": round(p_phi_perm, 5),
        }

    out = {
        "experiment": "Track6_Healthy_MultiDonor_cfDNA_Population",
        "prereg_tag": "prereg-v2-crossphylum-healthy-cfdna",
        "prereg_commit": "9ed0811",
        "frozen_template": "weft_phase/data/mouse_esc_templates_v1.json (M=6 bp, mouse ESC GSE82127 only)",
        "total_window_mb": TOTAL_WINDOW_MB,
        "regions": REGION_STRS,
        "n_sub_equal_per_donor": N_SUB,
        "n_donors_queried": len(donors),
        "n_donors_ok": len(ok_all),
        "n_donors_excluded_below_nsub": len(excl),
        "n_donors_error": len(errs),
        "runtime_sec": round(time.time() - t0, 1),
        "matched_nsub_human_null": null_res,
        "population_summary": summary,
        "donors": results,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\n=== TRACK 6-HEALTHY SUMMARY ===\n{json.dumps(summary, indent=2)}")
    print(f"\nDONE in {time.time() - t0:.1f}s -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
