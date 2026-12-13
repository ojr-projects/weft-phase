#!/usr/bin/env python3
"""Phase 2 Track 6-Healthy Unified v1.1.0 Runner (`1:8` K-Twins + `proj_gls_batch` + Short & Mono cfDNA).

Mirrors `pilot/track6_healthy_cfdna_population.py` + `pilot/track6_retabulate_unique_donors.py`
across the exact same 16 x 20-Mb (320 Mb) hg38 windows and 294 FinaleDB healthy WGS libraries
(278 unique individuals = 246 Cristiano + 32 Jiang, plus 16 repeat pairs), upgrading to
`weft_phase v1.1.0` (`1:8` K-twins, `proj_gls_batch`, equal event weights) and evaluating BOTH:
  1. `Short_100_150_5pEnd` at exact equal N_SUB = 50,000 paired events
  2. `Mono_160_175_Midpoint` (`N_SUB = 50,000` or all matched pairs if < 50,000)

Also computes the matched-N_SUB = 50,000 200-replicate human real-genome null under `1:8` K-twins.
Preserves all historical v1.0.0 `results/track6_*.json` untouched.

Supports `--bench-5` to time the first 5 donors before running all 294 libraries.
Writes:
  - results/v2_track6_healthy_cfdna_ktwins.json
  - results/v2_track6_unique_donors_summary.json
  - results/logs/v2_track6_run.log
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "pilot"))

import track6_healthy_cfdna_population as _t6mod
import weft_phase
from track6_healthy_cfdna_population import (
    CACHE_DIR,
    N_SUB,
    REGION_MAP,
    REGION_STRS,
    REGIONS,
    TABIX_BIN,
    TABIX_MAX_RETRIES,
    TOTAL_WINDOW_MB,
    _Local3merIndex,
    _fft_f0_per_base,
    _median_from_hist,
    fetch_healthy_donor_list,
    load_hg38_windows_and_masks,
    summarize_donor_group,
)
from track6_retabulate_unique_donors import _summarize_group as _summarize_unique_group
from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    F0_IDX,
    N_ON,
    T_STEP_146,
    build_masked_gls_matrix,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    proj_gls_batch,
    wrap_deg,
)

OUT_JSON = REPO_ROOT / "results" / "v2_track6_healthy_cfdna_ktwins.json"
OUT_UNIQ_JSON = REPO_ROOT / "results" / "v2_track6_unique_donors_summary.json"
LOG_PATH = REPO_ROOT / "results" / "logs" / "v2_track6_run.log"
MAX_WORKERS = 12

TABIX_BIN = os.environ.get("WEFT_TABIX_BIN") or (TABIX_BIN if Path(TABIX_BIN).exists() else (shutil.which("tabix") or "tabix"))
CACHE_DIR = Path(os.environ.get("WEFT_T6_CACHE_DIR", str(CACHE_DIR)))
_t6mod.CACHE_DIR = CACHE_DIR


class _Tee:
    def __init__(self, orig, fh):
        self.orig = orig
        self.fh = fh

    def write(self, s: str) -> int:
        self.orig.write(s)
        if not self.fh.closed:
            self.fh.write(s)
            self.fh.flush()
        return len(s)

    def flush(self) -> None:
        self.orig.flush()
        if not self.fh.closed:
            self.fh.flush()


class _Local3merKTwinsIndex(_Local3merIndex):
    """Extends `_Local3merIndex` to sample up to `k` distinct local 3-mer twins without replacement."""

    def match_k_flat(
        self,
        pos: np.ndarray,
        rng: np.random.Generator,
        k: int = 8,
        min_d: int = 200,
        max_d: int = 500,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Vectorized exact SRS without replacement of up to `k` distinct local 3-mer twins.

        Returns `(kept_pos, flat_twins, lens)` as flat 1D `int64` arrays.
        """
        if pos.size == 0:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, empty
        kc, l_lo, cnt_l, r_lo, cnt_r = self._range_bounds(pos, min_d=min_d, max_d=max_d)
        tot = cnt_l + cnt_r
        has = np.flatnonzero((kc >= 0) & (tot > 0))
        if has.size == 0:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, empty

        kept_pos = pos[has]
        nt = tot[has]
        nl = cnt_l[has]
        ll = l_lo[has]
        rl = r_lo[has]
        lens = np.minimum(nt, k).astype(np.int64)
        ends = np.cumsum(lens)
        starts = ends - lens
        flat_twins = np.empty(int(ends[-1]), dtype=np.int64)

        idx_le = np.flatnonzero(nt <= k)
        if idx_le.size:
            nt_le = nt[idx_le]
            ends_le = np.cumsum(nt_le)
            starts_le = ends_le - nt_le
            picks_le = np.arange(int(ends_le[-1]), dtype=np.int64) - np.repeat(starts_le, nt_le)
            nl_rep = np.repeat(nl[idx_le], nt_le)
            ll_rep = np.repeat(ll[idx_le], nt_le)
            rl_rep = np.repeat(rl[idx_le], nt_le)
            arr_ix = np.where(picks_le < nl_rep, ll_rep + picks_le, rl_rep + (picks_le - nl_rep))
            dst_le = np.repeat(starts[idx_le], nt_le) + picks_le
            flat_twins[dst_le] = self.sorted_pos[arr_ix]

        idx_mid = np.flatnonzero((nt > k) & (nt <= 64))
        if idx_mid.size:
            nt_mid = nt[idx_mid]
            max_nt = int(nt_mid.max())
            u = rng.random((idx_mid.size, max_nt))
            u[np.arange(max_nt)[None, :] >= nt_mid[:, None]] = 2.0
            picks_mid = np.argpartition(u, k, axis=1)[:, :k]
            arr_ix = np.where(
                picks_mid < nl[idx_mid][:, None],
                ll[idx_mid][:, None] + picks_mid,
                rl[idx_mid][:, None] + (picks_mid - nl[idx_mid][:, None]),
            )
            dst_mid = starts[idx_mid][:, None] + np.arange(k, dtype=np.int64)[None, :]
            flat_twins[dst_mid.ravel()] = self.sorted_pos[arr_ix.ravel()]

        idx_hi = np.flatnonzero(nt > 64)
        if idx_hi.size:
            nt_hi = nt[idx_hi]
            picks_hi = rng.integers(0, nt_hi[:, None], size=(idx_hi.size, k), dtype=np.int64)
            for _ in range(8):
                sp = np.sort(picks_hi, axis=1)
                bad = np.flatnonzero(np.any(sp[:, 1:] == sp[:, :-1], axis=1))
                if bad.size == 0:
                    break
                picks_hi[bad] = rng.integers(0, nt_hi[bad, None], size=(bad.size, k), dtype=np.int64)
            else:
                sp = np.sort(picks_hi, axis=1)
                bad = np.flatnonzero(np.any(sp[:, 1:] == sp[:, :-1], axis=1))
                for bi in bad.tolist():
                    picks_hi[bi] = rng.choice(int(nt_hi[bi]), size=k, replace=False)
            arr_ix = np.where(
                picks_hi < nl[idx_hi][:, None],
                ll[idx_hi][:, None] + picks_hi,
                rl[idx_hi][:, None] + (picks_hi - nl[idx_hi][:, None]),
            )
            dst_hi = starts[idx_hi][:, None] + np.arange(k, dtype=np.int64)[None, :]
            flat_twins[dst_hi.ravel()] = self.sorted_pos[arr_ix.ravel()]

        return kept_pos, flat_twins, lens


def _score_selected_ktwins(
    sel_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]],
    seqb_map: dict[str, np.ndarray],
    P_m6: np.ndarray,
    w_conj_list: list[np.ndarray],
    n_tot: int,
    compute_gc: bool = False,
) -> tuple[dict, float]:
    """Compute rank12 & WW-SS spectra via `proj_gls_batch` with unique twin deduplication."""
    F = P_m6.shape[1]
    z_sum_r12 = np.zeros(F, dtype=np.complex128)
    z_sum_ww = np.zeros(F, dtype=np.complex128)
    win_offs = np.arange(-73, 74, dtype=np.int64)
    gc_sum = 0
    gc_tot = 0

    for c, _, _ in REGIONS:
        ps, flat_all, lens_all = sel_by_c[c]
        if ps.size == 0:
            continue
        sb = seqb_map[c]
        tw_ends = np.cumsum(lens_all)
        tw_starts = tw_ends - lens_all
        for st in range(0, ps.size, 10000):
            en = min(st + 10000, ps.size)
            pb = ps[st:en]
            lb = lens_all[st:en]
            enc_ev = sb[pb[:, None] + win_offs[None, :]]
            if compute_gc:
                gc_sum += int(((enc_ev == 1) | (enc_ev == 2)).sum())
                gc_tot += int(enc_ev.size)
            z_ev_list = proj_gls_batch(enc_ev, P_m6, w_conj_list)
            flat_tw = flat_all[int(tw_starts[st]) : int(tw_ends[en - 1])]
            u_tw, inv_tw = np.unique(flat_tw, return_inverse=True)
            z_tw_u_list = proj_gls_batch(sb[u_tw[:, None] + win_offs[None, :]], P_m6, w_conj_list)

            ends = np.cumsum(lb)
            starts = ends - lb

            for chi, target_sum in ((0, z_sum_r12), (1, z_sum_ww)):
                z_tw_flat = z_tw_u_list[chi][inv_tw]
                csum = np.zeros((flat_tw.size + 1, F), dtype=np.complex128)
                np.cumsum(z_tw_flat, axis=0, out=csum[1:])
                z_ctrl = (csum[ends] - csum[starts]) / lb[:, None]
                target_sum += (z_ev_list[chi] - z_ctrl).sum(axis=0)

    def _pack(z_sum: np.ndarray) -> dict:
        zb = z_sum / float(max(n_tot, 1))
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

    gc_frac = (gc_sum / max(gc_tot, 1)) if compute_gc else 0.0
    return {"rank12": _pack(z_sum_r12), "WW-SS": _pack(z_sum_ww)}, gc_frac


def _subsample_and_match_ktwins(
    pos_by_c: dict[str, np.ndarray],
    n_cap: int,
    rng: np.random.Generator,
    matchers: dict[str, _Local3merKTwinsIndex],
    k_twins: int,
) -> tuple[dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]], int, float]:
    """Subsample across all 16 regions BEFORE sampling 1:K twins."""
    reg_parts = [np.full(pos_by_c[c].size, ci, dtype=np.int16) for ci, (c, _, _) in enumerate(REGIONS) if pos_by_c[c].size]
    pos_parts = [pos_by_c[c] for c, _, _ in REGIONS if pos_by_c[c].size]
    all_reg = np.concatenate(reg_parts) if reg_parts else np.empty(0, dtype=np.int16)
    all_pos = np.concatenate(pos_parts) if pos_parts else np.empty(0, dtype=np.int64)
    n_m = int(all_pos.size)
    n_take = min(n_m, n_cap) if n_cap > 0 else n_m
    if n_m > n_take:
        sel_idx = rng.choice(n_m, size=n_take, replace=False)
        sub_reg = all_reg[sel_idx]
        sub_pos = all_pos[sel_idx]
    else:
        sub_reg = all_reg
        sub_pos = all_pos

    sel_by_c: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    ke_sum = 0
    n_used = 0
    for ci, (c, _, _) in enumerate(REGIONS):
        m = sub_reg == ci
        ps_c = np.sort(sub_pos[m]) if np.any(m) else np.empty(0, dtype=np.int64)
        kp, flat_tw, lens = matchers[c].match_k_flat(ps_c, rng, k=k_twins, min_d=200, max_d=500)
        sel_by_c[c] = (kp, flat_tw, lens)
        ke_sum += int(lens.sum())
        n_used += int(kp.size)
    return sel_by_c, n_used, (ke_sum / max(n_used, 1))


def process_one_donor_v2(
    donor: dict,
    seqb_map: dict[str, np.ndarray],
    win_ok: dict[str, np.ndarray],
    matchers: dict[str, _Local3merKTwinsIndex],
    P_m6: np.ndarray,
    w_conj_list: list[np.ndarray],
    k_twins: int,
    seed: int,
) -> dict:
    t0 = time.time()
    eid = donor["eid"]
    url = donor["s3_url"]
    tbi_cache_dir = CACHE_DIR / "tbi_tmp_v2"
    tbi_cache_dir.mkdir(parents=True, exist_ok=True)
    wdir = tbi_cache_dir / eid
    cmd = [TABIX_BIN, url] + REGION_STRS

    short_by_c: dict[str, list[int]] = {}
    mono_by_c: dict[str, list[int]] = {}
    len_hist = np.zeros(51, dtype=np.int64)
    n_50_250 = n_100_150 = n_160_175 = n_tot_mq30 = 0
    last_err = ""
    rc = -1

    try:
        for attempt in range(TABIX_MAX_RETRIES):
            wdir.mkdir(exist_ok=True)
            short_by_c = {c: [] for c, _, _ in REGIONS}
            mono_by_c = {c: [] for c, _, _ in REGIONS}
            len_hist = np.zeros(51, dtype=np.int64)
            n_50_250 = n_100_150 = n_160_175 = n_tot_mq30 = 0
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
                    if int(p[3]) < 30:
                        continue
                    n_tot_mq30 += 1
                    st, en = int(p[1]), int(p[2])
                    flen = en - st
                    if 50 <= flen <= 250:
                        n_50_250 += 1
                    c = p[0]
                    if 100 <= flen <= 150:
                        n_100_150 += 1
                        len_hist[flen - 100] += 1
                        if c in REGION_MAP:
                            s0, e0 = REGION_MAP[c]
                            strand = p[4].strip()
                            rel = (st if strand == "+" else (en - 1)) - s0
                            if 75 <= rel < (e0 - s0 - 76) and win_ok[c][rel]:
                                short_by_c[c].append(rel)
                    elif 160 <= flen <= 175:
                        n_160_175 += 1
                        if c in REGION_MAP:
                            s0, e0 = REGION_MAP[c]
                            rel = ((st + en) // 2) - s0
                            if 75 <= rel < (e0 - s0 - 76) and win_ok[c][rel]:
                                mono_by_c[c].append(rel)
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

    rng = np.random.default_rng(seed)

    def _thin_and_filter_matchable(pos_map: dict[str, list[int]], seed_off: int) -> tuple[dict[str, np.ndarray], int, int]:
        out_m: dict[str, np.ndarray] = {}
        n_th = 0
        n_m = 0
        for ci, (c, _, _) in enumerate(REGIONS):
            arr = np.asarray(pos_map[c], dtype=np.int64)
            if arr.size == 0:
                out_m[c] = np.empty(0, dtype=np.int64)
                continue
            th = greedy_thin_positions(arr, min_dist=200, seed=seed + seed_off + ci * 13)
            n_th += int(th.size)
            m = matchers[c].has_match(th)
            kept = th[m]
            out_m[c] = kept
            n_m += int(kept.size)
        return out_m, n_th, n_m

    short_m, n_th_short, n_m_short = _thin_and_filter_matchable(short_by_c, 0)
    mono_m, n_th_mono, n_m_mono = _thin_and_filter_matchable(mono_by_c, 1000)

    short_frac = n_100_150 / max(n_50_250, 1)
    med_short_len = _median_from_hist(len_hist, offset=100)

    if n_m_short < N_SUB:
        return {
            **donor,
            "status": "EXCLUDED_BELOW_NSUB",
            "n_tot_mq30_in_windows": n_tot_mq30,
            "n_short_100_150": n_100_150,
            "n_thinned_200bp": n_th_short,
            "n_matched_pairs": n_m_short,
            "short_frac_100_150_of_50_250": round(short_frac, 4),
            "median_short_len_bp": round(med_short_len, 2),
            "runtime_sec": round(time.time() - t0, 1),
        }

    sel_short, n_s_used, keff_s = _subsample_and_match_ktwins(short_m, N_SUB, rng, matchers, k_twins)
    scores_short, gc_short = _score_selected_ktwins(sel_short, seqb_map, P_m6, w_conj_list, n_s_used, compute_gc=True)

    mono_entry: dict = {"n_mono_160_175": n_160_175, "n_thinned_200bp": n_th_mono, "n_matched_pairs": n_m_mono}
    if n_m_mono >= 1000:
        sel_mono, n_m_used, keff_m = _subsample_and_match_ktwins(mono_m, N_SUB, rng, matchers, k_twins)
        scores_mono, _ = _score_selected_ktwins(sel_mono, seqb_map, P_m6, w_conj_list, n_m_used, compute_gc=False)
        mono_entry.update({
            "status": "OK_NSUB" if n_m_used == N_SUB else "OK_FULL_BELOW_NSUB",
            "n_used": n_m_used,
            "K_eff_mean": round(keff_m, 3),
            **scores_mono,
        })
    else:
        mono_entry["status"] = "INSUFFICIENT_MONO"

    return {
        **donor,
        "status": "OK",
        "n_sub": n_s_used,
        "k_twins_requested": int(k_twins),
        "K_eff_mean_short": round(keff_s, 3),
        "n_tot_mq30_in_windows": n_tot_mq30,
        "n_short_100_150": n_100_150,
        "n_thinned_200bp": n_th_short,
        "n_matched_pairs": n_m_short,
        "short_frac_100_150_of_50_250": round(short_frac, 4),
        "median_short_len_bp": round(med_short_len, 2),
        "mean_window_gc": round(gc_short, 4),
        **scores_short,
        "mono_160_175": mono_entry,
        "runtime_sec": round(time.time() - t0, 1),
    }


def _fast_sample_without_replacement(cand: np.ndarray, k_draw: int, rng: np.random.Generator) -> np.ndarray:
    """Exact uniform SRS without replacement in O(k_draw log k_draw) instead of O(N_cand)."""
    n = cand.size
    if k_draw >= n:
        return cand.copy()
    idx = np.unique(rng.integers(0, n, size=k_draw + max(128, k_draw // 25), dtype=np.int64))
    while idx.size < k_draw:
        extra = rng.integers(0, n, size=(k_draw - idx.size) + 128, dtype=np.int64)
        idx = np.unique(np.concatenate([idx, extra]))
    if idx.size > k_draw:
        idx = idx[rng.choice(idx.size, size=k_draw, replace=False)]
    return cand[idx]


def run_matched_nsub_human_null_ktwins(
    seqs: dict[str, str],
    win_ok: dict[str, np.ndarray],
    matchers: dict[str, _Local3merKTwinsIndex],
    P_m6: np.ndarray,
    tmpl6: dict,
    k_twins: int = 8,
    n_reps: int = 200,
    seed: int = 909,
) -> dict:
    """200-replicate human real-genome null at EXACT N_SUB = 50,000 under 1:8 K-twins."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    w12_c = tmpl6["w12"].conj()
    www_c = tmpl6["w_ww"].conj()
    P_f0 = P_m6[:, F0_IDX]

    z_r12_re = np.zeros(n_reps, dtype=np.float64)
    z_r12_im = np.zeros(n_reps, dtype=np.float64)
    z_ww_re = np.zeros(n_reps, dtype=np.float64)
    z_ww_im = np.zeros(n_reps, dtype=np.float64)
    n_rep = np.zeros(n_reps, dtype=np.int64)
    keff_sum = 0
    keff_cnt = 0

    n_reg = len(REGIONS)
    per_c_ns = [N_SUB // n_reg + (1 if i < (N_SUB % n_reg) else 0) for i in range(n_reg)]

    for ci, (c, _, _) in enumerate(REGIONS):
        s = seqs[c]
        n = len(s)
        zr12, zi12 = _fft_f0_per_base(s, w12_c, P_f0)
        zrww, ziww = _fft_f0_per_base(s, www_c, P_f0)

        cand = np.flatnonzero(win_ok[c] & (matchers[c].codes >= 0))
        cand = cand[(cand >= 75) & (cand < n - 76)]
        cand = cand[matchers[c].has_match(cand)]
        need = per_c_ns[ci]
        draw_k = min(cand.size, int(need * 1.35) + 256)

        for r_i in range(n_reps):
            raw_ps = _fast_sample_without_replacement(cand, draw_k, rng)
            th = greedy_thin_positions(raw_ps, min_dist=200, seed=int(rng.integers(0, 2**31 - 1)))
            ps = rng.choice(th, size=need, replace=False) if th.size >= need else th
            kp, flat, lens_arr = matchers[c].match_k_flat(ps, rng, k=k_twins, min_d=200, max_d=500)
            lens = lens_arr.astype(np.float64)
            ends = np.cumsum(lens_arr)
            starts = ends - lens_arr

            def _mean_tw(arr: np.ndarray) -> np.ndarray:
                cs = np.zeros(flat.size + 1, dtype=np.float64)
                np.cumsum(arr[flat], out=cs[1:])
                return (cs[ends] - cs[starts]) / lens

            n_rep[r_i] += int(kp.size)
            z_r12_re[r_i] += float(np.sum(zr12[kp] - _mean_tw(zr12)))
            z_r12_im[r_i] += float(np.sum(zi12[kp] - _mean_tw(zi12)))
            z_ww_re[r_i] += float(np.sum(zrww[kp] - _mean_tw(zrww)))
            z_ww_im[r_i] += float(np.sum(ziww[kp] - _mean_tw(ziww)))
            if r_i < 10:
                keff_sum += flat.size
                keff_cnt += int(kp.size)

    denom = np.maximum(n_rep.astype(np.float64), 1.0)
    z_r12_re /= denom
    z_r12_im /= denom
    z_ww_re /= denom
    z_ww_im /= denom
    phis_r12 = np.degrees(np.arctan2(z_r12_im, z_r12_re))
    phis_ww = np.degrees(np.arctan2(z_ww_im, z_ww_re))
    keff_m = keff_sum / max(keff_cnt, 1)
    print(
        f"  [Matched-N_sub={N_SUB:,d} 1:{k_twins} human null] Keff={keff_m:.2f} {n_reps} reps in {time.time()-t0:.1f}s: "
        f"r12 mean={z_r12_re.mean():+.6f}, sd={z_r12_re.std(ddof=1):.6f}, p05..p95=[{np.percentile(z_r12_re,5):+.5f}, {np.percentile(z_r12_re,95):+.5f}]",
        flush=True,
    )
    return {
        "n_sub": N_SUB,
        "k_twins": int(k_twins),
        "K_eff_mean": round(keff_m, 3),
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


def write_unique_donor_summary(out_data: dict) -> None:
    libs = out_data["donors"]
    by_ind: dict[str, list[dict]] = {}
    for row in libs:
        if row.get("status") != "OK":
            continue
        sn = row.get("sample_name") or row["eid"]
        base = re.sub(r"_Rep\d*$", "", sn, flags=re.I)
        by_ind.setdefault(base, []).append(row)

    primary_rows: list[dict] = []
    repeat_pairs: list[dict] = []
    for base, grp in sorted(by_ind.items()):
        non_rep = [r for r in grp if not re.search(r"_Rep\d*$", r.get("sample_name") or "", flags=re.I)]
        rep = [r for r in grp if re.search(r"_Rep\d*$", r.get("sample_name") or "", flags=re.I)]
        p_row = non_rep[0] if non_rep else grp[0]
        primary_rows.append(p_row)
        if rep and non_rep:
            a, b = non_rep[0], rep[0]
            repeat_pairs.append({
                "individual_id": base,
                "primary_eid": a["eid"],
                "repeat_eid": b["eid"],
                "primary_s0_r12": a["rank12"]["signed_0deg"],
                "repeat_s0_r12": b["rank12"]["signed_0deg"],
                "diff_s0_r12": round(float(b["rank12"]["signed_0deg"] - a["rank12"]["signed_0deg"]), 6),
                "diff_s0_ww": round(float(b["WW-SS"]["signed_0deg"] - a["WW-SS"]["signed_0deg"]), 6),
                "diff_phi_r12_deg": round(float(((b["rank12"]["phi_deg"] - a["rank12"]["phi_deg"] + 180.0) % 360.0) - 180.0), 2),
                "diff_phi_ww_deg": round(float(((b["WW-SS"]["phi_deg"] - a["WW-SS"]["phi_deg"] + 180.0) % 360.0) - 180.0), 2),
            })

    cris = [r for r in primary_rows if "Cristiano" in r["cohort"]]
    jiang = [r for r in primary_rows if "Jiang" in r["cohort"]]

    diffs_r12 = np.array([p["diff_s0_r12"] for p in repeat_pairs], dtype=np.float64) if repeat_pairs else np.empty(0)
    diffs_ww = np.array([p["diff_s0_ww"] for p in repeat_pairs], dtype=np.float64) if repeat_pairs else np.empty(0)
    dphi_r12 = np.array([p["diff_phi_r12_deg"] for p in repeat_pairs], dtype=np.float64) if repeat_pairs else np.empty(0)
    c_s0 = np.array([r["rank12"]["signed_0deg"] for r in cris], dtype=np.float64)
    cris_total_sd = float(np.std(c_s0, ddof=1)) if c_s0.size > 1 else 0.0
    tech_sd = float(np.std(diffs_r12, ddof=1) / math.sqrt(2.0)) if diffs_r12.size > 1 else 0.0
    tech_rms = float(np.sqrt(np.mean(diffs_r12 ** 2) / 2.0)) if diffs_r12.size > 0 else 0.0
    null_sd = float(out_data["matched_nsub_human_null"]["sd_signed_0deg"])
    imp_bio_tech = math.sqrt(max(0.0, cris_total_sd ** 2 - tech_sd ** 2))
    imp_bio_null = math.sqrt(max(0.0, cris_total_sd ** 2 - null_sd ** 2))

    # Summarize Mono 160-175 across unique individuals where Mono >= 50k (N_SUB) & across all unique >= 1000
    mono_nsub_rows = []
    for r in primary_rows:
        m = r.get("mono_160_175", {})
        if m.get("status") == "OK_NSUB":
            mono_nsub_rows.append({"rank12": m["rank12"], "WW-SS": m["WW-SS"], "cohort": r["cohort"], "eid": r["eid"]})

    mono_summary = {"n_individuals_at_nsub_50k": len(mono_nsub_rows)}
    if len(mono_nsub_rows) >= 5:
        rng_m = np.random.default_rng(20261213)
        for ch in ("rank12", "WW-SS"):
            ms0 = np.array([r[ch]["signed_0deg"] for r in mono_nsub_rows], dtype=np.float64)
            mphi = np.array([r[ch]["phi_deg"] for r in mono_nsub_rows], dtype=np.float64)
            mrnb = np.array([r[ch]["R_nb"] for r in mono_nsub_rows], dtype=np.float64)
            bm = ms0[rng_m.integers(0, ms0.size, size=(10000, ms0.size))].mean(axis=1)
            mono_summary[ch] = {
                "signed_0deg_mean": round(float(ms0.mean()), 6),
                "signed_0deg_mean_boot95_ci": [round(float(np.percentile(bm, 2.5)), 6), round(float(np.percentile(bm, 97.5)), 6)],
                "frac_signed_0deg_gt_0": round(float(np.mean(ms0 > 0.0)), 4),
                "R_nb_median": round(float(np.median(mrnb)), 3),
                "frac_R_nb_ge_2": round(float(np.mean(mrnb >= 2.0)), 4),
                "frac_within_30deg_of_0": round(float(np.mean(np.abs(((mphi + 180.0) % 360.0) - 180.0) <= 30.0)), 4),
            }

    uniq_out = {
        "weft_phase_version": weft_phase.__version__,
        "n_libraries_ok": sum(r.get("status") == "OK" for r in libs),
        "n_unique_individuals": len(primary_rows),
        "n_cristiano_unique": len(cris),
        "n_jiang_unique": len(jiang),
        "n_repeat_pairs": len(repeat_pairs),
        "unique_summaries": {
            "combined_unique_healthy": _summarize_unique_group(primary_rows, seed=901, include_cohort_cov=True),
            "cristiano_unique_healthy": _summarize_unique_group(cris, seed=902, include_cohort_cov=False),
            "jiang_unique_healthy": _summarize_unique_group(jiang, seed=903, include_cohort_cov=False),
        },
        "mono_160_175_unique_nsub": mono_summary,
        "technical_replicate_variance": {
            "n_repeat_pairs": len(repeat_pairs),
            "per_library_tech_sd_r12_from_diff_sd": round(tech_sd, 6),
            "per_library_tech_sd_r12_from_rms": round(tech_rms, 6),
            "matched_50k_human_null_sd_r12": round(null_sd, 6),
            "cristiano_total_sd_r12": round(cris_total_sd, 6),
            "implied_bio_sd_r12_vs_tech": round(imp_bio_tech, 6),
            "implied_bio_sd_r12_vs_null": round(imp_bio_null, 6),
            "bio_var_share_of_total_vs_tech": round((imp_bio_tech ** 2) / max(cris_total_sd ** 2, 1e-12), 4),
            "median_abs_diff_phi_r12_deg": round(float(np.median(np.abs(dphi_r12))), 2) if dphi_r12.size else 0.0,
        },
    }
    OUT_UNIQ_JSON.write_text(json.dumps(uniq_out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote unique donor summary -> {OUT_UNIQ_JSON}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bench-5", action="store_true", help="Time first 5 donors + null and project total runtime")
    ap.add_argument("--workers", type=int, default=MAX_WORKERS, help="Concurrent tabix donor workers")
    args = ap.parse_args()

    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    log_fh = LOG_PATH.open("w", encoding="utf-8") if not args.bench_5 else None
    if log_fh is not None:
        sys.stdout = _Tee(sys.__stdout__, log_fh)

    t0 = time.time()
    print(f"=== Phase 2 Track 6-Healthy v1.1.0 Run (weft_phase v{weft_phase.__version__}, 1:8 K-twins, workers={args.workers}) ===", flush=True)
    tmpls = load_mouse_templates()
    tmpl6 = tmpls[6]
    P_m6 = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=6.0, taper="dpss", nw=1.0)
    w_conj_list = [tmpl6["w12"].conj(), tmpl6["w_ww"].conj()]

    seqs, win_ok = load_hg38_windows_and_masks()
    seqb_map = {c: BASE_LUT[np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8)] for c, _, _ in REGIONS}
    print(f"  Building 3-mer K-twins indices across {len(REGIONS)} x 20-Mb ({TOTAL_WINDOW_MB} Mb)...", flush=True)
    matchers = {c: _Local3merKTwinsIndex(seqs[c], win_ok[c]) for c, _, _ in REGIONS}

    donors = fetch_healthy_donor_list()
    print(f"  Fetched {len(donors)} healthy hg38 WGS donors", flush=True)

    if args.bench_5:
        c0 = REGIONS[0][0]
        m0 = matchers[c0]
        rng_chk = np.random.default_rng(12345)
        cand0 = np.flatnonzero(win_ok[c0] & (m0.codes >= 0))
        cand0 = cand0[(cand0 >= 75) & (cand0 < len(seqs[c0]) - 76)]
        cand0 = cand0[m0.has_match(cand0)]
        test_ps = rng_chk.choice(cand0, size=500, replace=False)
        kc0, _, cnt_l0, _, cnt_r0 = m0._range_bounds(test_ps, min_d=200, max_d=500)
        tot_exp0 = cnt_l0 + cnt_r0
        kp0, flat0, lens0 = m0.match_k_flat(test_ps, rng_chk, k=8, min_d=200, max_d=500)
        assert kp0.size == 500 and lens0.size == 500 and flat0.size == int(lens0.sum())
        ends0 = np.cumsum(lens0)
        starts0 = ends0 - lens0
        for idx_c in range(500):
            tw = flat0[int(starts0[idx_c]) : int(ends0[idx_c])]
            assert tw.size == min(int(tot_exp0[idx_c]), 8)
            assert np.unique(tw).size == tw.size
            dists = np.abs(tw - int(kp0[idx_c]))
            assert np.all((dists >= 200) & (dists <= 500))
            assert np.all(m0.codes[tw] == int(kc0[idx_c]))
        print("  [PASS] match_k_flat 500-event exactness assertion verified", flush=True)

        t_null0 = time.time()
        _ = run_matched_nsub_human_null_ktwins(seqs, win_ok, matchers, P_m6, tmpl6, k_twins=8, n_reps=200, seed=909)
        t_null_200 = time.time() - t_null0
        t_d0 = time.time()
        sub = donors[:12]
        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            b_res = list(ex.map(lambda id_: process_one_donor_v2(id_[1], seqb_map, win_ok, matchers, P_m6, w_conj_list, 8, 5000 + id_[0] * 37), enumerate(sub)))
        t_12 = time.time() - t_d0
        proj_donors = t_12 * (len(donors) / 12.0)
        tot_min = (t_null_200 + proj_donors) / 60.0
        print(f"BENCH_12: null_200={t_null_200:.1f}s | 12_donors={t_12:.1f}s | proj_294={proj_donors:.1f}s ({tot_min:.1f} min)")
        for r in b_res:
            print(" ", r["eid"], r["status"], "short_Keff=", r.get("K_eff_mean_short"), "mono=", r.get("mono_160_175", {}).get("status"), "n_used=", r.get("mono_160_175", {}).get("n_used"))
        return

    null_res = run_matched_nsub_human_null_ktwins(seqs, win_ok, matchers, P_m6, tmpl6, k_twins=8, n_reps=200, seed=909)

    results = []
    done = 0
    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        futs = {
            ex.submit(process_one_donor_v2, d, seqb_map, win_ok, matchers, P_m6, w_conj_list, 8, 5000 + i * 37): d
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

    if ok_cris and ok_jiang:
        ac = np.array([r["rank12"]["signed_0deg"] for r in ok_cris], dtype=np.float64)
        aj = np.array([r["rank12"]["signed_0deg"] for r in ok_jiang], dtype=np.float64)
        u_stat, p_mw = stats.mannwhitneyu(ac, aj, alternative="two-sided")
        pc_rad = np.deg2rad(np.array([r["rank12"]["phi_deg"] for r in ok_cris], dtype=np.float64))
        pj_rad = np.deg2rad(np.array([r["rank12"]["phi_deg"] for r in ok_jiang], dtype=np.float64))
        phi_c = wrap_deg(float(np.degrees(np.arctan2(np.sin(pc_rad).mean(), np.cos(pc_rad).mean()))))
        phi_j = wrap_deg(float(np.degrees(np.arctan2(np.sin(pj_rad).mean(), np.cos(pj_rad).mean()))))
        obs_dphi = wrap_deg(phi_c - phi_j)
        rng_p = np.random.default_rng(804)
        all_cos = np.concatenate([np.cos(pc_rad), np.cos(pj_rad)])
        all_sin = np.concatenate([np.sin(pc_rad), np.sin(pj_rad)])
        nc, nt = pc_rad.size, all_cos.size
        ge = 0
        for _ in range(10000):
            perm = rng_p.permutation(nt)
            dp = abs(wrap_deg(float(np.degrees(np.arctan2(all_sin[perm[:nc]].mean(), all_cos[perm[:nc]].mean()) - np.arctan2(all_sin[perm[nc:]].mean(), all_cos[perm[nc:]].mean())))))
            if dp >= abs(obs_dphi) - 1e-12:
                ge += 1
        summary["Cristiano_vs_Jiang_rank12"] = {
            "diff_signed_0deg_mean": round(float(ac.mean() - aj.mean()), 6),
            "ratio_signed_0deg_mean": round(float(ac.mean() / aj.mean()), 3) if abs(aj.mean()) > 1e-9 else None,
            "mannwhitney_U": float(u_stat),
            "mannwhitney_p": float(p_mw),
            "cristiano_circular_mean_deg": round(phi_c, 2),
            "jiang_circular_mean_deg": round(phi_j, 2),
            "diff_circular_mean_deg": round(obs_dphi, 2),
            "circular_mean_perm_p_10000": round(float((1 + ge) / 10001), 5),
        }

    out = {
        "experiment": "Track6_Healthy_MultiDonor_cfDNA_Population_V2_KTWINS_1TO8",
        "weft_phase_version": weft_phase.__version__,
        "total_window_mb": TOTAL_WINDOW_MB,
        "regions": REGION_STRS,
        "n_sub_equal_per_donor": N_SUB,
        "k_twins_requested": 8,
        "n_donors_queried": len(donors),
        "n_donors_ok": len(ok_all),
        "n_donors_excluded_below_nsub": len(excl),
        "n_donors_error": len(errs),
        "runtime_sec": round(time.time() - t0, 1),
        "matched_nsub_human_null": null_res,
        "population_summary": summary,
        "donors": results,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    write_unique_donor_summary(out)
    print(f"\nDONE in {time.time() - t0:.1f}s -> {OUT_JSON}", flush=True)
    if log_fh is not None:
        sys.stdout = sys.__stdout__
        log_fh.close()


if __name__ == "__main__":
    main()
