#!/usr/bin/env python3
"""Phase 2 Track 5 Unified v1.1.0 Runner (`1:8` K-Twins + `[200, 1500]` Sparse Fallback + `proj_gls_batch`).

Mirrors `pilot/track5_cross_phylum_uv.py` (exact dm6/ce11 parses, whole-148-bp masks, PATC strata,
S2 withheld dyad bridge, and 8h/24h/48h/64PP strata) while upgrading A1 map-free estimation to
`weft_phase v1.1.0` (`k_twins=8`, `[200, 1500]` fallback when K_eff < 4.0, `proj_gls_batch`,
equal event weights) and calibrating the 200-replicate matched-N real-genome null under `1:8` K-twins.

Preserves all historical v1.0.0 `results/track5_*.json` untouched.
Writes:
  - results/v2_track5_cross_phylum_ktwins.json
  - results/logs/v2_track5_run.log
"""
from __future__ import annotations

import gc
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "pilot"))

import weft_phase
from track5_cross_phylum_uv import (
    CE11_CHROMS,
    DM6_CHROMS,
    EXT_DIR,
    _KmerLocalMatcher,
    _genome_rank12_f0_real,
    compute_a1_cells_minus_naked,
    filter_and_thin,
    load_fasta,
    load_npz_dict,
    parse_ce11_beds,
    parse_dm6_wigs,
    run_fly_s2_bridge_overlay,
    summarize_a1_arm,
    to_half_int_148_mask,
)
from weft_phase.dsp import (
    ALL_FREQS,
    BASE_LUT,
    N_ON,
    T_STEP_147_HALF,
    build_masked_gls_matrix,
    load_mouse_templates,
    proj_gls_batch,
    wrap_deg,
)

OUT_JSON = REPO_ROOT / "results" / "v2_track5_cross_phylum_ktwins.json"
LOG_PATH = REPO_ROOT / "results" / "logs" / "v2_track5_run.log"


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


class _KmerKTwinsMatcher(_KmerLocalMatcher):
    """Extends exact O(log N) `_KmerLocalMatcher` to sample up to `k` distinct local twins."""

    def sample_k_controls(
        self,
        ps: np.ndarray,
        rng: np.random.Generator,
        k: int = 8,
    ) -> tuple[np.ndarray, list[np.ndarray]]:
        if ps.size == 0 or self.keys_s.size == 0:
            return np.empty(0, dtype=np.int64), []
        ok_code = self.codes[ps] >= 0
        idx_ok = np.flatnonzero(ok_code)
        if idx_ok.size == 0:
            return np.empty(0, dtype=np.int64), []
        lo_l, hi_l, lo_r, hi_r = self._window_slices(ps[idx_ok])
        n_l = hi_l - lo_l
        n_r = hi_r - lo_r
        n_tot = n_l + n_r
        has = np.flatnonzero(n_tot > 0)
        if has.size == 0:
            return np.empty(0, dtype=np.int64), []

        kept_ps = ps[idx_ok[has]]
        pools: list[np.ndarray] = []
        for hi_idx in has.tolist():
            nt = int(n_tot[hi_idx])
            nl = int(n_l[hi_idx])
            ll = int(lo_l[hi_idx])
            lr = int(lo_r[hi_idx])
            if nt <= k:
                picks = np.arange(nt, dtype=np.int64)
            elif nt <= 128:
                picks = rng.choice(nt, size=k, replace=False)
            else:
                chosen: set[int] = set()
                while len(chosen) < k:
                    chosen.add(int(rng.integers(0, nt)))
                picks = np.fromiter(chosen, dtype=np.int64, count=k)
            arr_ix = np.where(picks < nl, ll + picks, lr + (picks - nl))
            pools.append(self.pos_s[arr_ix])
        return kept_ps, pools


def match_local_kmer_ktwins(
    pos_by_c: dict[str, np.ndarray],
    seqs: dict[str, str],
    valid_mask: dict[str, np.ndarray],
    k_mode: str = "6mer",
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 500,
    d_max_fallback: int = 1500,
    keff_thresh: float = 4.0,
    seed: int = 101,
    matchers_cache: dict[tuple[str, int, str, int], _KmerKTwinsMatcher] | None = None,
) -> tuple[dict[str, np.ndarray], dict[str, list[np.ndarray]], dict]:
    """Match up to `k_twins` distinct local k-mer controls per event, expanding to [d_min, d_max_fallback] if K_eff < keff_thresh."""
    rng = np.random.default_rng(seed)

    def _run_band(cur_dmax: int, cur_rng: np.random.Generator):
        kept_p: dict[str, np.ndarray] = {}
        kept_pools: dict[str, list[np.ndarray]] = {}
        ke_parts: list[np.ndarray] = []
        for c, ps in pos_by_c.items():
            if ps.size == 0:
                kept_p[c] = np.empty(0, dtype=np.int64)
                kept_pools[c] = []
                continue
            ck = (c, id(valid_mask[c]), k_mode, cur_dmax)
            matcher = matchers_cache.get(ck) if matchers_cache is not None else None
            if matcher is None:
                matcher = _KmerKTwinsMatcher(seqs[c], valid_mask[c], k_mode=k_mode, min_d=d_min, max_d=cur_dmax)
                if matchers_cache is not None:
                    matchers_cache[ck] = matcher
            kp, pls = matcher.sample_k_controls(ps, cur_rng, k=k_twins)
            kept_p[c] = kp
            kept_pools[c] = pls
            if pls:
                ke_parts.append(np.asarray([pl.size for pl in pls], dtype=np.int64))
        ke_all = np.concatenate(ke_parts) if ke_parts else np.empty(0, dtype=np.int64)
        return kept_p, kept_pools, ke_all

    kept_p, kept_pools, ke_all = _run_band(d_max, rng)
    mean_keff = float(np.mean(ke_all)) if ke_all.size else 0.0
    fallback = False
    active_dmax = d_max
    if k_twins > 1 and d_max < d_max_fallback and (ke_all.size == 0 or mean_keff < keff_thresh):
        rng_fb = np.random.default_rng(int(rng.integers(0, 2**31 - 1)))
        kept_p, kept_pools, ke_all = _run_band(d_max_fallback, rng_fb)
        mean_keff = float(np.mean(ke_all)) if ke_all.size else 0.0
        fallback = True
        active_dmax = d_max_fallback

    meta = {
        "k_twins_requested": int(k_twins),
        "K_eff_mean": round(mean_keff, 3),
        "control_band_bp": [int(d_min), int(active_dmax)],
        "band_fallback_triggered": bool(fallback),
    }
    return kept_p, kept_pools, meta


def compute_a1_macroblocks_ktwins(
    kept_pos: dict[str, np.ndarray],
    kept_pools: dict[str, list[np.ndarray]],
    seqs: dict[str, str],
    P_m: np.ndarray,
    tmpl: dict,
    chroms: list[str],
) -> tuple[dict[str, dict[int, np.ndarray]], dict[int, int]]:
    """Fast `proj_gls_batch` computation of per-10-kb-macroblock K-twins residuals (half-int M=6 bp)."""
    c_to_i = {c: i for i, c in enumerate(chroms)}
    F = P_m.shape[1]
    w_conj_list = [tmpl["w12"].conj(), tmpl["w_ww"].conj()]
    mb_z: dict[str, dict[int, np.ndarray]] = {"rank12": {}, "WW-SS": {}}
    mb_n: dict[int, int] = {}
    win_offs = np.arange(-73, 75, dtype=np.int64)  # half-int 148-bp window -> 147 steps

    for c in chroms:
        ps = kept_pos.get(c, np.empty(0, dtype=np.int64))
        pls = kept_pools.get(c, [])
        if ps.size == 0:
            continue
        seq_b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii", errors="replace"), dtype=np.uint8)]
        ci = c_to_i[c]
        for st in range(0, ps.size, 12000):
            en = min(st + 12000, ps.size)
            pb = ps[st:en]
            plb = pls[st:en]
            mbs = ci * 1_000_000 + (pb // 10_000)
            um, im = np.unique(mbs, return_inverse=True)
            cnts = np.bincount(im, minlength=um.size)

            z_ev_list = proj_gls_batch(seq_b[pb[:, None] + win_offs[None, :]], P_m, w_conj_list)
            lens = np.asarray([pl.size for pl in plb], dtype=np.int64)
            flat_tw = np.concatenate(plb)
            u_tw, inv_tw = np.unique(flat_tw, return_inverse=True)
            z_tw_u_list = proj_gls_batch(seq_b[u_tw[:, None] + win_offs[None, :]], P_m, w_conj_list)

            ends = np.cumsum(lens)
            starts = np.empty_like(ends)
            starts[0] = 0
            starts[1:] = ends[:-1]

            for chi, m_name in enumerate(("rank12", "WW-SS")):
                z_tw_flat = z_tw_u_list[chi][inv_tw]
                csum = np.zeros((flat_tw.size + 1, F), dtype=np.complex128)
                np.cumsum(z_tw_flat, axis=0, out=csum[1:])
                z_ctrl = (csum[ends] - csum[starts]) / lens[:, None]
                zp = z_ev_list[chi] - z_ctrl
                gr = np.zeros((um.size, F), dtype=np.float64)
                gi = np.zeros((um.size, F), dtype=np.float64)
                np.add.at(gr, im, zp.real)
                np.add.at(gi, im, zp.imag)
                d_m = mb_z[m_name]
                for ui, mb_id in enumerate(um):
                    mid = int(mb_id)
                    if mid not in d_m:
                        d_m[mid] = gr[ui] + 1j * gi[ui]
                    else:
                        d_m[mid] += gr[ui] + 1j * gi[ui]
            for ui, mb_id in enumerate(um):
                mid = int(mb_id)
                mb_n[mid] = mb_n.get(mid, 0) + int(cnts[ui])
    return mb_z, mb_n


def run_matched_n_genome_null_ktwins(
    seqs: dict[str, str],
    valid_mask: dict[str, np.ndarray],
    P_m: np.ndarray,
    tmpl: dict,
    chroms: list[str],
    target_n: int,
    target_n_naked: int | None = None,
    k_mode: str = "6mer",
    k_twins: int = 8,
    d_min: int = 200,
    d_max: int = 500,
    n_reps: int = 200,
    seed: int = 707,
) -> dict:
    """Matched-real-N real-genome pseudo-event null under 1:K K-twins."""
    t0 = time.time()
    rng = np.random.default_rng(seed)
    w12_c = tmpl["w12"].conj()
    P_f0 = P_m[:, 6] if P_m.shape[1] > 6 else P_m[:, 0]
    from weft_phase.dsp import F0_IDX
    P_f0 = P_m[:, F0_IDX]
    target_n = int(target_n)
    target_n2 = int(target_n_naked) if (target_n_naked is not None and target_n_naked > 0) else target_n

    dip_counts = np.zeros(len(chroms), dtype=np.int64)
    for ci, c in enumerate(chroms):
        b = BASE_LUT[np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8)]
        vm = valid_mask[c]
        b0, b1 = b[:-1], b[1:]
        is_dip = (((b0 == 1) | (b0 == 3)) & ((b1 == 1) | (b1 == 3))) | (((b0 == 0) | (b0 == 2)) & ((b1 == 0) | (b1 == 2)))
        valid_dip = is_dip & vm[:-1]
        valid_dip[:75] = False
        valid_dip[vm.size - 76 :] = False
        dip_counts[ci] = int(valid_dip.sum())

    probs = dip_counts / max(float(dip_counts.sum()), 1.0)
    n1_by_rep_c = rng.multinomial(target_n, probs, size=n_reps)
    n2_by_rep_c = rng.multinomial(target_n2, probs, size=n_reps)

    arm1_sum = np.zeros(n_reps, dtype=np.float64)
    arm1_sq = np.zeros(n_reps, dtype=np.float64)
    arm1_n = np.zeros(n_reps, dtype=np.int64)
    arm2_sum = np.zeros(n_reps, dtype=np.float64)
    arm2_sq = np.zeros(n_reps, dtype=np.float64)
    arm2_n = np.zeros(n_reps, dtype=np.int64)
    cross_sq = np.zeros(n_reps, dtype=np.float64)
    keff_sum = 0.0
    keff_cnt = 0
    n_matchable_total = 0

    for ci, c in enumerate(chroms):
        s = seqs[c]
        vm = valid_mask[c]
        b = BASE_LUT[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        b0, b1 = b[:-1], b[1:]
        is_dip = (((b0 == 1) | (b0 == 3)) & ((b1 == 1) | (b1 == 3))) | (((b0 == 0) | (b0 == 2)) & ((b1 == 0) | (b1 == 2)))
        cand = np.flatnonzero(is_dip & vm[:-1])
        cand = cand[(cand >= 75) & (cand < vm.size - 76)]
        matcher = _KmerKTwinsMatcher(s, vm, k_mode=k_mode, min_d=d_min, max_d=d_max)
        has_m = matcher.has_match_mask(cand)
        matchable = cand[has_m]
        n_m = int(matchable.size)
        n_matchable_total += n_m
        if n_m == 0:
            continue

        z_re = _genome_rank12_f0_real(s, P_f0, w12_c)
        n_mb = (vm.size // 10_000) + 1
        for ri in range(n_reps):
            k1 = min(int(n1_by_rep_c[ri, ci]), n_m)
            k2 = min(int(n2_by_rep_c[ri, ci]), n_m)
            if k1 > 0:
                p1, pls1 = matcher.sample_k_controls(matchable[rng.choice(n_m, size=k1, replace=False)], rng, k=k_twins)
                lens1 = np.asarray([pl.size for pl in pls1], dtype=np.float64)
                flat1 = np.concatenate(pls1)
                csum1 = np.zeros(flat1.size + 1, dtype=np.float64)
                np.cumsum(z_re[flat1], out=csum1[1:])
                ends1 = np.cumsum(lens1.astype(np.int64))
                starts1 = np.empty_like(ends1)
                starts1[0] = 0
                starts1[1:] = ends1[:-1]
                zctrl1 = (csum1[ends1] - csum1[starts1]) / lens1
                d1 = z_re[p1] - zctrl1
                mb1 = p1 // 10_000
                s1_mb = np.bincount(mb1, weights=d1, minlength=n_mb)
                arm1_sum[ri] += float(d1.sum())
                arm1_sq[ri] += float(np.sum(s1_mb * s1_mb))
                arm1_n[ri] += int(p1.size)
                if ri < 10:
                    keff_sum += float(lens1.sum())
                    keff_cnt += int(p1.size)
            else:
                s1_mb = np.zeros(n_mb, dtype=np.float64)

            if k2 > 0:
                p2, pls2 = matcher.sample_k_controls(matchable[rng.choice(n_m, size=k2, replace=False)], rng, k=k_twins)
                lens2 = np.asarray([pl.size for pl in pls2], dtype=np.float64)
                flat2 = np.concatenate(pls2)
                csum2 = np.zeros(flat2.size + 1, dtype=np.float64)
                np.cumsum(z_re[flat2], out=csum2[1:])
                ends2 = np.cumsum(lens2.astype(np.int64))
                starts2 = np.empty_like(ends2)
                starts2[0] = 0
                starts2[1:] = ends2[:-1]
                zctrl2 = (csum2[ends2] - csum2[starts2]) / lens2
                d2 = z_re[p2] - zctrl2
                mb2 = p2 // 10_000
                s2_mb = np.bincount(mb2, weights=d2, minlength=n_mb)
                arm2_sum[ri] += float(d2.sum())
                arm2_sq[ri] += float(np.sum(s2_mb * s2_mb))
                arm2_n[ri] += int(p2.size)
            else:
                s2_mb = np.zeros(n_mb, dtype=np.float64)
            cross_sq[ri] += float(np.sum(s1_mb * s2_mb))

    eff_n = int(np.round(np.mean(arm1_n)))
    n1_f = np.maximum(arm1_n.astype(np.float64), 1.0)
    n2_f = np.maximum(arm2_n.astype(np.float64), 1.0)
    s0_vals = arm1_sum / n1_f
    se_vals = np.sqrt(arm1_sq) / n1_f
    z_vals = s0_vals / np.maximum(se_vals, 1e-18)

    rej_one = float(np.mean(z_vals >= 1.64485))
    rej_two = float(np.mean(np.abs(z_vals) >= 1.95996))

    s0_diff = arm1_sum / n1_f - arm2_sum / n2_f
    var_diff = np.maximum(arm1_sq / (n1_f * n1_f) + arm2_sq / (n2_f * n2_f) - 2.0 * cross_sq / (n1_f * n2_f), 0.0)
    z_diff = s0_diff / np.maximum(np.sqrt(var_diff), 1e-18)
    rej_diff_one = float(np.mean(z_diff >= 1.64485))
    rej_diff_two = float(np.mean(np.abs(z_diff) >= 1.95996))

    keff_mean = keff_sum / max(keff_cnt, 1)
    print(
        f"  [Matched-N 1:{k_twins} null k={k_mode} band=[{d_min},{d_max}]] Keff={keff_mean:.2f} N_rep={eff_n:,d} | "
        f"1arm rej2={100*rej_two:.1f}% (sd={s0_vals.std(ddof=1):.6f}) | 2arm-diff rej2={100*rej_diff_two:.1f}% ({time.time()-t0:.1f}s)",
        flush=True,
    )
    return {
        "k_mode": k_mode,
        "k_twins": int(k_twins),
        "control_band_bp": [int(d_min), int(d_max)],
        "K_eff_mean": round(keff_mean, 3),
        "n_matchable_genome_pool": int(n_matchable_total),
        "sampling_fraction": round(float(eff_n / max(n_matchable_total, 1)), 5),
        "target_n": int(target_n),
        "target_n_naked": int(target_n2),
        "n_per_rep": int(eff_n),
        "n_reps": int(n_reps),
        "mean_signed_0deg": round(float(s0_vals.mean()), 6),
        "sd_signed_0deg": round(float(s0_vals.std(ddof=1)), 6),
        "reject_one_sided_p005": round(rej_one, 4),
        "reject_two_sided_p005": round(rej_two, 4),
        "calibrated_two_sided_in_2_to_8p5pct": bool(0.02 <= rej_two <= 0.085),
        "paired_two_arm_diff": {
            "mean_signed_diff_0deg": round(float(s0_diff.mean()), 6),
            "sd_signed_diff_0deg": round(float(s0_diff.std(ddof=1)), 6),
            "reject_one_sided_p005": round(rej_diff_one, 4),
            "reject_two_sided_p005": round(rej_diff_two, 4),
            "calibrated_two_sided_in_2_to_8p5pct": bool(0.02 <= rej_diff_two <= 0.085),
        },
    }


def main() -> None:
    LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    log_fh = LOG_PATH.open("w", encoding="utf-8")
    sys.stdout = _Tee(sys.__stdout__, log_fh)
    t0 = time.time()

    print(f"=== Phase 2 Track 5 Cross-Phylum v1.1.0 Run (weft_phase v{weft_phase.__version__}, 1:8 K-twins) ===", flush=True)
    tmpls = load_mouse_templates()
    tmpl6 = tmpls[6]
    P_m6 = build_masked_gls_matrix(T_STEP_147_HALF, ALL_FREQS, mask_radius=6.0, taper="dpss", nw=1.0)

    # 1. Drosophila melanogaster (dm6, GSE267055)
    print("\n[1/2] Drosophila melanogaster (dm6, GSE267055)...", flush=True)
    dm6_seqs = load_fasta(EXT_DIR / "dm6/dm6.fa.gz", DM6_CHROMS)
    dm6_win = load_npz_dict(EXT_DIR / "dm6/dm6_whole147_mask.npz", DM6_CHROMS)
    dm6_win148 = to_half_int_148_mask(dm6_win)
    dm_dir = EXT_DIR / "dm6/gse267055"

    dm_raw = {
        "UV0hr_Rep1": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259006_*.wig.gz")), DM6_CHROMS),
        "UV0hr_Rep2": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259007_*.wig.gz")), DM6_CHROMS),
        "Naked_DNA": parse_dm6_wigs(sorted(dm_dir.glob("GSM8259008_*.wig.gz")), DM6_CHROMS),
    }
    dm_raw["UV0hr_Pooled"] = {c: np.unique(np.concatenate([dm_raw["UV0hr_Rep1"][c], dm_raw["UV0hr_Rep2"][c]])) for c in DM6_CHROMS}
    dm_thin, dm_counts = {}, {}
    for i, (nm, raw) in enumerate(dm_raw.items()):
        dm_thin[nm], dm_counts[nm] = filter_and_thin(raw, dm6_win148, min_dist=200, seed=1001 + i * 31)
        print(f"  dm6 {nm:14s}: {dm_counts[nm]}", flush=True)

    dm_cache: dict = {}
    dm_a1_by_k = {}
    for k_mode in ("6mer", "4mer", "3mer"):
        mb_store, arm_res = {}, {}
        for i, nm in enumerate(("UV0hr_Rep1", "UV0hr_Rep2", "UV0hr_Pooled", "Naked_DNA")):
            kp, pls, kmeta = match_local_kmer_ktwins(dm_thin[nm], dm6_seqs, dm6_win148, k_mode=k_mode, k_twins=8, seed=1200 + i * 17, matchers_cache=dm_cache)
            mz, mn = compute_a1_macroblocks_ktwins(kp, pls, dm6_seqs, P_m6, tmpl6, DM6_CHROMS)
            mb_store[nm] = (mz, mn)
            arm_res[nm] = summarize_a1_arm(mz, mn, seed=1300 + i * 19)
            arm_res[nm].update(kmeta)
            arm_res[nm]["match_rate"] = round(arm_res[nm]["n_pairs"] / max(dm_counts[nm]["n_thinned_200bp"], 1), 4)
        contrasts = {
            f"{cname}_minus_Naked": compute_a1_cells_minus_naked(
                mb_store[cname][0], mb_store[cname][1], mb_store["Naked_DNA"][0], mb_store["Naked_DNA"][1], seed=1400 + i * 23
            )
            for i, cname in enumerate(("UV0hr_Rep1", "UV0hr_Rep2", "UV0hr_Pooled"))
        }
        dm_a1_by_k[k_mode] = {"arms": arm_res, "paired_contrasts": contrasts}
        c1, c2 = contrasts["UV0hr_Rep1_minus_Naked"]["rank12"], contrasts["UV0hr_Rep2_minus_Naked"]["rank12"]
        ke1 = arm_res["UV0hr_Rep1"]["K_eff_mean"]
        b1 = arm_res["UV0hr_Rep1"]["control_band_bp"]
        print(
            f"  [dm6 1:8 k={k_mode} Keff={ke1:.2f} {b1}] Rep1-Naked: s0={c1['signed_diff_0deg']:+.5f} CI={c1['signed_diff_0deg_boot95_ci']} phi={c1['phi_diff_deg']:+.1f} p={c1['p_swap_one_sided_gt0']} | "
            f"Rep2-Naked: s0={c2['signed_diff_0deg']:+.5f} CI={c2['signed_diff_0deg_boot95_ci']} phi={c2['phi_diff_deg']:+.1f} p={c2['p_swap_one_sided_gt0']}",
            flush=True,
        )

    dm_dmax_use = dm_a1_by_k["6mer"]["arms"]["UV0hr_Rep1"]["control_band_bp"][1]
    dm_null = run_matched_n_genome_null_ktwins(
        dm6_seqs, dm6_win148, P_m6, tmpl6, DM6_CHROMS,
        target_n=dm_a1_by_k["6mer"]["arms"]["UV0hr_Rep1"]["n_pairs"],
        target_n_naked=dm_a1_by_k["6mer"]["arms"]["Naked_DNA"]["n_pairs"],
        k_mode="6mer", k_twins=8, d_min=200, d_max=dm_dmax_use, n_reps=200, seed=1501,
    )
    dm_bridge = run_fly_s2_bridge_overlay(dm6_seqs, dm6_win, EXT_DIR / "dm6/S2_nucleosome_map.bed", dm_thin, DM6_CHROMS, seed=1601)
    del dm6_seqs, dm6_win, dm6_win148, dm_raw, dm_cache, dm_thin
    gc.collect()

    # 2. Caenorhabditis elegans (ce11, GSE280347)
    print("\n[2/2] Caenorhabditis elegans (ce11, GSE280347)...", flush=True)
    ce11_seqs = load_fasta(EXT_DIR / "ce11/ce11.fa.gz", CE11_CHROMS)
    ce11_win = load_npz_dict(EXT_DIR / "ce11/ce11_whole147_mask.npz", CE11_CHROMS)
    ce11_win148 = to_half_int_148_mask(ce11_win)
    ce11_patc = load_npz_dict(EXT_DIR / "ce11/ce11_patc_scores.npz", CE11_CHROMS)

    ce_strata = {"whole_genome": ce11_win148, "outside_PATC_strict_100": {}, "outside_PATC_275": {}, "inside_PATC_100": {}, "inside_PATC_275": {}}
    for c in CE11_CHROMS:
        pm = ce11_patc[c]
        p100, p275 = (pm & 1) > 0, (pm & 2) > 0
        n = pm.size
        cs100 = np.concatenate(([0], np.cumsum(p100, dtype=np.int32)))
        cs275 = np.concatenate(([0], np.cumsum(p275, dtype=np.int32)))
        wh100, wh275 = np.zeros(n, dtype=np.bool_), np.zeros(n, dtype=np.bool_)
        wh100[73 : n - 74] = (cs100[148 : n + 1] - cs100[0 : n - 147]) > 0
        wh275[73 : n - 74] = (cs275[148 : n + 1] - cs275[0 : n - 147]) > 0
        ce_strata["outside_PATC_strict_100"][c] = ce11_win148[c] & (~wh100)
        ce_strata["outside_PATC_275"][c] = ce11_win148[c] & (~wh275)
        ce_strata["inside_PATC_100"][c] = ce11_win148[c] & wh100
        ce_strata["inside_PATC_275"][c] = ce11_win148[c] & wh275

    ce_dir = EXT_DIR / "ce11/gse280347"
    ce_specs = {
        "CPD_0h_Rep1": [ce_dir / "GSM8595188_R1WTL1CPD0h_dip.bed.gz"],
        "CPD_0h_Rep2": [ce_dir / "GSM8595189_R2WTL1CPD0h_dip.bed.gz"],
        "CPD_nak_Rep1": [ce_dir / "GSM9094672_R1WTL1CPDnak_dip.bed.gz"],
        "CPD_nak_Rep2": [ce_dir / "GSM9094676_R2WTL1CPDnak_dip.bed.gz"],
        "CPD_noUV_Rep1": [ce_dir / "GSM9097180_R1WTL1CPDnoUV_dip.bed.gz"],
        "CPD_noUV_Rep2": [ce_dir / "GSM9094677_R2WTL1CPDnoUV_dip.bed.gz"],
        "CPD_8h_Rep1": [ce_dir / "GSM8595190_R1WTL1CPD8h_dip.bed.gz"],
        "CPD_8h_Rep2": [ce_dir / "GSM8595191_R2WTL1CPD8h_dip.bed.gz"],
        "CPD_24h_Rep1": [ce_dir / "GSM8595192_R1WTL1CPD24h_dip.bed.gz"],
        "CPD_24h_Rep2": [ce_dir / "GSM8595193_R2WTL1CPD24h_dip.bed.gz"],
        "CPD_48h_Rep1": [ce_dir / "GSM8595194_R1WTL1CPD48h_dip.bed.gz"],
        "CPD_48h_Rep2": [ce_dir / "GSM8595195_R2WTL1CPD48h_dip.bed.gz"],
        "64PP_0h_Rep1": [ce_dir / "GSM8595180_R1WTL1640h_dip.bed.gz"],
        "64PP_0h_Rep2": [ce_dir / "GSM8595181_R2WTL1640h_dip.bed.gz"],
        "64PP_nak_Rep1": [ce_dir / "GSM9094670_R1WTL164nak_dip.bed.gz"],
        "64PP_nak_Rep2": [ce_dir / "GSM9094674_R2WTL164nak_dip.bed.gz"],
        "64PP_noUV_Rep1": [ce_dir / "GSM9097179_R1WTL164noUV_dip.bed.gz"],
        "64PP_noUV_Rep2": [ce_dir / "GSM9094675_R2WTL164noUV_dip.bed.gz"],
    }
    ce_primary_names = ("CPD_0h_Rep1", "CPD_0h_Rep2", "CPD_nak_Rep1", "CPD_nak_Rep2", "CPD_noUV_Rep1", "CPD_noUV_Rep2")
    ce_raw = {nm: parse_ce11_beds(ce_specs[nm], CE11_CHROMS) for nm in ce_primary_names}
    ce_raw["CPD_0h_Pooled"] = {c: np.unique(np.concatenate([ce_raw["CPD_0h_Rep1"][c], ce_raw["CPD_0h_Rep2"][c]])) for c in CE11_CHROMS}
    ce_raw["CPD_nak_Pooled"] = {c: np.unique(np.concatenate([ce_raw["CPD_nak_Rep1"][c], ce_raw["CPD_nak_Rep2"][c]])) for c in CE11_CHROMS}

    ce_arm_names = ("CPD_0h_Rep1", "CPD_0h_Rep2", "CPD_0h_Pooled", "CPD_nak_Rep1", "CPD_nak_Rep2", "CPD_nak_Pooled", "CPD_noUV_Rep1", "CPD_noUV_Rep2")
    ce_cache: dict = {}
    ce_primary = {}
    nak_mb_np = {}

    for st_name in ("outside_PATC_strict_100", "outside_PATC_275", "inside_PATC_100", "inside_PATC_275", "whole_genome"):
        vm = ce_strata[st_name]
        k_list = ("6mer", "4mer", "3mer") if st_name in ("outside_PATC_strict_100", "outside_PATC_275", "whole_genome") else ("6mer", "4mer")
        ce_primary[st_name] = {}
        st_thin, st_counts = {}, {}
        for i, nm in enumerate(ce_arm_names):
            st_thin[nm], st_counts[nm] = filter_and_thin(ce_raw[nm], vm, min_dist=200, seed=2000 + i * 17)
        for k_mode in k_list:
            ce_cache.clear()
            gc.collect()
            mb_s, arm_r = {}, {}
            for i, nm in enumerate(ce_arm_names):
                kp, pls, kmeta = match_local_kmer_ktwins(st_thin[nm], ce11_seqs, vm, k_mode=k_mode, k_twins=8, seed=2200 + i * 23, matchers_cache=ce_cache)
                mz, mn = compute_a1_macroblocks_ktwins(kp, pls, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
                mb_s[nm] = (mz, mn)
                arm_r[nm] = summarize_a1_arm(mz, mn, seed=2300 + i * 29)
                arm_r[nm].update(kmeta)
                arm_r[nm]["counts"] = st_counts[nm]
                arm_r[nm]["match_rate"] = round(arm_r[nm]["n_pairs"] / max(st_counts[nm]["n_thinned_200bp"], 1), 4)
            if st_name == "outside_PATC_strict_100" and k_mode == "6mer":
                nak_mb_np["CPD_nak_Rep1"] = mb_s["CPD_nak_Rep1"]
                nak_mb_np["CPD_nak_Rep2"] = mb_s["CPD_nak_Rep2"]
            contrasts = {
                "CPD_0h_Rep1_minus_nak_Rep1": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep1"][0], mb_s["CPD_0h_Rep1"][1], mb_s["CPD_nak_Rep1"][0], mb_s["CPD_nak_Rep1"][1], seed=2401),
                "CPD_0h_Rep2_minus_nak_Rep2": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep2"][0], mb_s["CPD_0h_Rep2"][1], mb_s["CPD_nak_Rep2"][0], mb_s["CPD_nak_Rep2"][1], seed=2402),
                "CPD_0h_Rep1_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep1"][0], mb_s["CPD_0h_Rep1"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2405),
                "CPD_0h_Rep2_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Rep2"][0], mb_s["CPD_0h_Rep2"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2406),
                "CPD_0h_Pooled_minus_nak_Pooled": compute_a1_cells_minus_naked(mb_s["CPD_0h_Pooled"][0], mb_s["CPD_0h_Pooled"][1], mb_s["CPD_nak_Pooled"][0], mb_s["CPD_nak_Pooled"][1], seed=2407),
                "CPD_noUV_Rep1_minus_nak_Rep1": compute_a1_cells_minus_naked(mb_s["CPD_noUV_Rep1"][0], mb_s["CPD_noUV_Rep1"][1], mb_s["CPD_nak_Rep1"][0], mb_s["CPD_nak_Rep1"][1], seed=2403),
                "CPD_noUV_Rep2_minus_nak_Rep2": compute_a1_cells_minus_naked(mb_s["CPD_noUV_Rep2"][0], mb_s["CPD_noUV_Rep2"][1], mb_s["CPD_nak_Rep2"][0], mb_s["CPD_nak_Rep2"][1], seed=2404),
            }
            ce_primary[st_name][k_mode] = {"arms": arm_r, "paired_contrasts": contrasts}
            r1, r2 = contrasts["CPD_0h_Rep1_minus_nak_Rep1"].get("rank12"), contrasts["CPD_0h_Rep2_minus_nak_Rep2"].get("rank12")
            ke_c = arm_r["CPD_0h_Rep1"]["K_eff_mean"]
            b_c = arm_r["CPD_0h_Rep1"]["control_band_bp"]
            if r1 and r2:
                print(
                    f"  [ce11 {st_name:23s} 1:8 k={k_mode} Keff={ke_c:.2f} {b_c}] "
                    f"R1-nak: s0={r1['signed_diff_0deg']:+.5f} CI={r1['signed_diff_0deg_boot95_ci']} phi={r1['phi_diff_deg']:+.1f} | "
                    f"R2-nak: s0={r2['signed_diff_0deg']:+.5f} CI={r2['signed_diff_0deg_boot95_ci']} phi={r2['phi_diff_deg']:+.1f}",
                    flush=True,
                )

    del ce_raw, st_thin, mb_s
    ce_cache.clear()
    gc.collect()

    ce100_dmax = ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_0h_Rep1"]["control_band_bp"][1]
    ce275_dmax = ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_0h_Rep1"]["control_band_bp"][1]
    cewg_dmax = ce_primary["whole_genome"]["6mer"]["arms"]["CPD_0h_Rep1"]["control_band_bp"][1]
    ce_null_nonpatc = run_matched_n_genome_null_ktwins(
        ce11_seqs, ce_strata["outside_PATC_strict_100"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["outside_PATC_strict_100"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", k_twins=8, d_min=200, d_max=ce100_dmax, n_reps=200, seed=2501,
    )
    ce_null_nonpatc275 = run_matched_n_genome_null_ktwins(
        ce11_seqs, ce_strata["outside_PATC_275"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", k_twins=8, d_min=200, d_max=ce275_dmax, n_reps=200, seed=2503,
    )
    ce_null_wg = run_matched_n_genome_null_ktwins(
        ce11_seqs, ce_strata["whole_genome"], P_m6, tmpl6, CE11_CHROMS,
        target_n=ce_primary["whole_genome"]["6mer"]["arms"]["CPD_0h_Rep1"]["n_pairs"],
        target_n_naked=ce_primary["whole_genome"]["6mer"]["arms"]["CPD_nak_Rep1"]["n_pairs"],
        k_mode="6mer", k_twins=8, d_min=200, d_max=cewg_dmax, n_reps=200, seed=2502,
    )

    print("\n  Running DESCRIPTIVE C. elegans CPD 8h/24h/48h repair time course (outside PATC, 1:8 6-mer)...", flush=True)
    vm_np = ce_strata["outside_PATC_strict_100"]
    ce_descriptive_repair = {}
    for i, (tp, rep, nak_key) in enumerate([
        ("8h", "Rep1", "CPD_nak_Rep1"), ("8h", "Rep2", "CPD_nak_Rep2"),
        ("24h", "Rep1", "CPD_nak_Rep1"), ("24h", "Rep2", "CPD_nak_Rep2"),
        ("48h", "Rep1", "CPD_nak_Rep1"), ("48h", "Rep2", "CPD_nak_Rep2"),
    ]):
        nm = f"CPD_{tp}_{rep}"
        raw_nm = parse_ce11_beds(ce_specs[nm], CE11_CHROMS)
        th, cnt = filter_and_thin(raw_nm, vm_np, min_dist=200, seed=2600 + i * 17)
        del raw_nm
        kp, pls, kmeta = match_local_kmer_ktwins(th, ce11_seqs, vm_np, k_mode="6mer", k_twins=8, seed=2650 + i * 19, matchers_cache=ce_cache)
        mz, mn = compute_a1_macroblocks_ktwins(kp, pls, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
        arm = summarize_a1_arm(mz, mn, seed=2700 + i * 23)
        arm.update(kmeta)
        arm["counts"] = cnt
        con = compute_a1_cells_minus_naked(mz, mn, nak_mb_np[nak_key][0], nak_mb_np[nak_key][1], seed=2750 + i * 29)
        ce_descriptive_repair[nm] = {"arm": arm, "minus_naked": con}
        c_r = con["rank12"]
        print(f"    [DESCRIPTIVE {nm:12s}] Keff={kmeta['K_eff_mean']:.2f} s0={c_r['signed_diff_0deg']:+.5f} CI={c_r['signed_diff_0deg_boot95_ci']} phi={c_r['phi_diff_deg']:+.1f}", flush=True)

    print("\n  Running EXPLORATORY C. elegans (6-4)PP 0h/naked/noUV (outside PATC, 1:8 6-mer)...", flush=True)
    ce_exploratory_64 = {"arms": {}, "paired_contrasts": {}}
    mb_64 = {}
    for i, nm in enumerate(("64PP_0h_Rep1", "64PP_0h_Rep2", "64PP_nak_Rep1", "64PP_nak_Rep2", "64PP_noUV_Rep1", "64PP_noUV_Rep2")):
        raw_nm = parse_ce11_beds(ce_specs[nm], CE11_CHROMS)
        th, cnt = filter_and_thin(raw_nm, vm_np, min_dist=200, seed=2800 + i * 17)
        del raw_nm
        kp, pls, kmeta = match_local_kmer_ktwins(th, ce11_seqs, vm_np, k_mode="6mer", k_twins=8, seed=2850 + i * 19, matchers_cache=ce_cache)
        mz, mn = compute_a1_macroblocks_ktwins(kp, pls, ce11_seqs, P_m6, tmpl6, CE11_CHROMS)
        mb_64[nm] = (mz, mn)
        arm = summarize_a1_arm(mz, mn, seed=2900 + i * 23)
        arm.update(kmeta)
        arm["counts"] = cnt
        ce_exploratory_64["arms"][nm] = arm
    ce_exploratory_64["paired_contrasts"]["64PP_0h_Rep1_minus_nak_Rep1"] = compute_a1_cells_minus_naked(
        mb_64["64PP_0h_Rep1"][0], mb_64["64PP_0h_Rep1"][1], mb_64["64PP_nak_Rep1"][0], mb_64["64PP_nak_Rep1"][1], seed=2951
    )
    ce_exploratory_64["paired_contrasts"]["64PP_0h_Rep2_minus_nak_Rep2"] = compute_a1_cells_minus_naked(
        mb_64["64PP_0h_Rep2"][0], mb_64["64PP_0h_Rep2"][1], mb_64["64PP_nak_Rep2"][0], mb_64["64PP_nak_Rep2"][1], seed=2952
    )
    for k, v in ce_exploratory_64["paired_contrasts"].items():
        r = v["rank12"]
        print(f"    [EXPLORATORY {k}] s0={r['signed_diff_0deg']:+.5f} CI={r['signed_diff_0deg_boot95_ci']} phi={r['phi_diff_deg']:+.1f}", flush=True)

    # Automatic verdict checks
    dm_r1 = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Rep1_minus_Naked"]["rank12"]
    dm_r2 = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Rep2_minus_Naked"]["rank12"]
    dm_br = dm_bridge["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]
    dm_mf_pool = dm_a1_by_k["6mer"]["paired_contrasts"]["UV0hr_Pooled_minus_Naked"]["rank12"]
    bridge_dphi = abs(wrap_deg(dm_br["phi_diff_deg"] - dm_mf_pool["phi_diff_deg"]))
    ce275_r1 = ce_primary["outside_PATC_275"]["6mer"]["paired_contrasts"]["CPD_0h_Rep1_minus_nak_Rep1"]["rank12"]
    ce275_r2 = ce_primary["outside_PATC_275"]["6mer"]["paired_contrasts"]["CPD_0h_Rep2_minus_nak_Rep2"]["rank12"]
    ce275_u1 = ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_noUV_Rep1"]["rank12"]
    ce275_u2 = ce_primary["outside_PATC_275"]["6mer"]["arms"]["CPD_noUV_Rep2"]["rank12"]

    verdicts = {
        "drosophila_primary_6mer_1to8": {
            "rep1_lower95_gt_0": dm_r1["lower95_gt_0"],
            "rep2_lower95_gt_0": dm_r2["lower95_gt_0"],
            "rep1_phi_within_30_of_0": dm_r1["phi_within_30deg_of_0"],
            "rep2_phi_within_30_of_0": dm_r2["phi_within_30deg_of_0"],
            "matched_N_null_calibrated": dm_null["calibrated_two_sided_in_2_to_8p5pct"],
            "matched_N_paired_diff_null_calibrated": dm_null["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
            "fly_bridge_dphi_deg": round(bridge_dphi, 2),
            "fly_bridge_within_30deg": bool(bridge_dphi <= 30.0 and dm_br["signed_diff_0deg_boot95_ci"][0] > 0.0),
        },
        "celegans_primary_outside_PATC_275_6mer_1to8": {
            "rep1_lower95_gt_0": ce275_r1["lower95_gt_0"],
            "rep2_lower95_gt_0": ce275_r2["lower95_gt_0"],
            "rep1_phi_within_30_of_0": ce275_r1["phi_within_30deg_of_0"],
            "rep2_phi_within_30_of_0": ce275_r2["phi_within_30deg_of_0"],
            "noUV_rep1_null": bool(ce275_u1["signed_0deg_boot95_ci"][0] <= 0.0 or ce275_u1["p_signed_0deg_one_sided_flip"] > 0.05),
            "noUV_rep2_null": bool(ce275_u2["signed_0deg_boot95_ci"][0] <= 0.0 or ce275_u2["p_signed_0deg_one_sided_flip"] > 0.05),
            "matched_N_null_calibrated": ce_null_nonpatc275["calibrated_two_sided_in_2_to_8p5pct"],
            "matched_N_paired_diff_null_calibrated": ce_null_nonpatc275["paired_two_arm_diff"]["calibrated_two_sided_in_2_to_8p5pct"],
        },
    }

    out = {
        "experiment": "Track5_CrossPhylum_ZeroMap_UV_Drosophila_Celegans_V2_KTWINS_1TO8",
        "weft_phase_version": weft_phase.__version__,
        "runtime_sec": round(time.time() - t0, 1),
        "verdicts": verdicts,
        "drosophila_GSE267055": {
            "counts": dm_counts,
            "A1_mapfree_by_kmer": dm_a1_by_k,
            "matched_N_pseudo_event_null": dm_null,
            "withheld_S2_dyad_bridge": dm_bridge,
        },
        "celegans_GSE280347": {
            "primary_0h_CPD_by_PATC_stratum": ce_primary,
            "matched_N_pseudo_event_null_outside_PATC_strict_100": ce_null_nonpatc,
            "matched_N_pseudo_event_null_outside_PATC_275": ce_null_nonpatc275,
            "matched_N_pseudo_event_null_whole_genome": ce_null_wg,
            "descriptive_CPD_repair_timecourse_outside_PATC": ce_descriptive_repair,
            "exploratory_64PP_outside_PATC": ce_exploratory_64,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\n=== TRACK 5 v2 VERDICTS ===\n{json.dumps(verdicts, indent=2)}")
    print(f"\nDONE in {time.time() - t0:.1f}s -> {OUT_JSON}", flush=True)
    sys.stdout = sys.__stdout__
    log_fh.close()


if __name__ == "__main__":
    main()
