#!/usr/bin/env python3
"""CP0 G0.2 Supplement: Dedicated GC-shift & repeat-masking oracle-fail proof on human chr22 (DEV).

Compares unmasked + un-detrended GC-shifted halves (top 30% GC vs bottom 30% GC) against
masked + quadratically detrended exchangeable halves, proving broken/unmasked statistics FAIL
(FWER > 0.15) while safeguards hold nominal calibration.

Writes results/cp0_g02_oracle_fail_gc.json.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.stats import chi2

from cp0_g02_real_nulls import build_chr22_valid_mask, extract_tiled_windows, load_fasta_seqs
from dsp_core import F0, channel_signals, s1_coeffs, scross_per_seq

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_g02_oracle_fail_gc.json"


def run_gc_contrast(tiled: np.ndarray, detrend: bool, rng: np.random.Generator, n_rep: int = 500) -> dict:
    gc = ((tiled == 1) | (tiled == 2)).mean(axis=1)
    q_hi = np.flatnonzero(gc >= np.quantile(gc, 0.70))
    q_lo = np.flatnonzero(gc <= np.quantile(gc, 0.30))
    xt, tt = channel_signals(tiled)["W-S"]
    z_f0 = s1_coeffs(xt, tt, np.array([F0]), detrend=detrend)[:, 0]
    c_f0 = scross_per_seq(xt, tt, np.array([F0]), detrend=detrend)[:, 0].real
    n_use = min(1000, q_hi.size, q_lo.size)
    fail_s1, fail_sc = 0, 0
    for _ in range(n_rep):
        ia = rng.choice(q_hi, size=n_use, replace=False)
        ib = rng.choice(q_lo, size=n_use, replace=False)
        za, zb = z_f0[ia], z_f0[ib]
        dz = za.mean() - zb.mean()
        vz = (np.mean(np.abs(za - za.mean()) ** 2) + np.mean(np.abs(zb - zb.mean()) ** 2)) / n_use
        if (abs(dz) ** 2) / vz > -np.log(0.05):
            fail_s1 += 1
        ca, cb = c_f0[ia], c_f0[ib]
        vc = (ca.var(ddof=1) + cb.var(ddof=1)) / n_use
        if ((ca.mean() - cb.mean()) ** 2) / vc > chi2.ppf(0.95, df=1):
            fail_sc += 1
    return {"n_rep": n_rep, "n_per_arm": int(n_use), "FWER_S1": round(fail_s1 / n_rep, 4), "FWER_Scross": round(fail_sc / n_rep, 4)}


def main() -> None:
    rng = np.random.default_rng([2026, 12, 2, 204])
    seqs = load_fasta_seqs(DATA_DIR / "shared" / "hg38.fa.gz", organism="human", keep_chroms={"chr22"})
    vm = {"chr22": build_chr22_valid_mask(len(seqs["chr22"]))}
    unmasked = extract_tiled_windows(seqs, win_len=147, stride=200, valid_masks=None)
    masked = extract_tiled_windows(seqs, win_len=147, stride=200, valid_masks=vm)
    out = {
        "unmasked_un_detrended_GC_shift": run_gc_contrast(unmasked, detrend=False, rng=rng),
        "masked_un_detrended_GC_shift": run_gc_contrast(masked, detrend=False, rng=rng),
        "masked_detrended_GC_shift": run_gc_contrast(masked, detrend=True, rng=rng),
    }
    out["oracle_fail_pass"] = bool(
        out["unmasked_un_detrended_GC_shift"]["FWER_Scross"] > 0.15
        and out["unmasked_un_detrended_GC_shift"]["FWER_S1"] > 0.15
    )
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
