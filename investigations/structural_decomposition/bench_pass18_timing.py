#!/usr/bin/env python3
"""1-unit timing benchmark on hg38 DEV for Pass 18 calibration sweeps."""
from __future__ import annotations

import gc
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "investigations" / "k_twins_power"))

import corduroy
from investigations.corduroy_guard import enforce_corduroy_split_lock
from data_loaders import load_hg38_split_and_masks

HG38_DEV_CHROMS = (
    "chr1", "chr3", "chr5", "chr7", "chr9", "chr11",
    "chr13", "chr15", "chr17", "chr19", "chr22",
)
TMPL_PATH = REPO_ROOT / "investigations" / "translational_positioning" / "results" / "mm9_translational_template_dev.json"


def read_vmhwm_gb() -> float:
    try:
        for line in Path("/proc/self/status").read_text(encoding="ascii").splitlines():
            if line.startswith("VmHWM:"):
                kb = int(line.split()[1])
                return kb / (1024.0 * 1024.0)
    except OSError:
        pass
    return -1.0


def sample_uniform_rejection(
    win501: dict[str, np.ndarray],
    probs: np.ndarray,
    valid_fracs: dict[str, float],
    n_total: int,
    rng: np.random.Generator,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray]]:
    counts = rng.multinomial(n_total, probs)
    ev_by_c, grp_by_c = {}, {}
    for c, k in zip(HG38_DEV_CHROMS, counts):
        k_i = int(k)
        if k_i <= 0:
            ev_by_c[c] = np.empty(0, dtype=np.int64)
            grp_by_c[c] = np.empty(0, dtype=np.int32)
            continue
        w = win501[c]
        lo, hi = 252, len(w) - 252
        p_ok = max(valid_fracs[c], 0.05)
        acc = []
        while True:
            cur_n = acc[0].size if acc else 0
            need = k_i - cur_n
            draw_n = min(int(need * 1.4 / p_ok) + 4096, 2_000_000)
            cand = rng.integers(lo, hi, size=draw_n, dtype=np.int64)
            cand = cand[w[cand] != 0]
            cand = np.unique(cand) if not acc else np.unique(np.concatenate([acc[0], cand]))
            acc = [cand]
            if cand.size >= k_i:
                picks = np.sort(rng.choice(cand, size=k_i, replace=False)).astype(np.int64)
                ev_by_c[c] = picks
                grp_by_c[c] = rng.integers(0, 20, size=picks.size, dtype=np.int32)
                break
    return ev_by_c, grp_by_c


def main() -> None:
    enforce_corduroy_split_lock("DEV")
    t_load0 = time.time()
    hg38_seqs, _base_ok, win147_ok = load_hg38_split_and_masks("DEV")
    del _base_ok
    win501 = {c: corduroy.expand_win147_to_win501(win147_ok[c].astype(np.uint8)) for c in HG38_DEV_CHROMS}
    del win147_ok
    gc.collect()
    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs
    gc.collect()

    counts_ok = np.array([int(np.count_nonzero(win501[c][252:-252])) for c in HG38_DEV_CHROMS], dtype=np.float64)
    probs = counts_ok / counts_ok.sum()
    valid_fracs = {c: float(cnt) / max(len(win501[c]) - 504, 1) for c, cnt in zip(HG38_DEV_CHROMS, counts_ok)}

    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    t_load = time.time() - t_load0
    print(f"Index load time: {t_load:.2f}s | VmHWM after load+gc: {read_vmhwm_gb():.2f} GB", flush=True)

    rng = np.random.default_rng(777)
    scan_times, dec_times = {}, {}
    for n in [15_000, 70_000, 150_000]:
        ev, grp = sample_uniform_rejection(win501, probs, valid_fracs, n, rng)
        t0 = time.time()
        _ = idx.scan(ev, template=tmpl, mask_radius=6, thin_bp=200, k_twins=8, n_perm=999, n_boot=200, seed=1)
        dt_s = time.time() - t0
        scan_times[n] = dt_s

        t1 = time.time()
        _ = idx.decompose(ev, groups_by_c=grp, mask_radius=6, thin_bp=200, k_twins=8, n_perm=299, n_perm_spatial=299, donor_n_perm=999, include_macro_blocks=False, seed=1)
        dt_d = time.time() - t1
        dec_times[n] = dt_d
        print(f"N={n:7d} | scan(999perm,200boot)={dt_s:.3f}s | decompose(299perm,999donor)={dt_d:.3f}s", flush=True)

    q1_proj = sum(3 * 200 * scan_times[n] for n in [15_000, 70_000, 150_000]) + 800 * scan_times[70_000]
    s2b_proj = sum(3 * 200 * dec_times[n] for n in [15_000, 70_000, 150_000]) + 600 * dec_times[70_000]
    tot_min = (q1_proj + s2b_proj) / 60.0
    print(f"Projected total Milestone 2 calibration runtime: Q1={q1_proj/60:.1f} min, S2B={s2b_proj/60:.1f} min, TOTAL={tot_min:.1f} min", flush=True)
    print(f"Peak VmHWM: {read_vmhwm_gb():.2f} GB", flush=True)


if __name__ == "__main__":
    main()
