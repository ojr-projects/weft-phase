#!/usr/bin/env python3
"""DEV-Only Steer 77 Diagnostic: Sequence-Matched (7-mer & 9-mer) Controls for EP5a & EP5b.

Evaluates on strictly DEV chromosomes (`CORDUROY_DEV_LOCK.json` sealed):
1. EP5b (`GSE296340` physical dyad overlay across K562_NHS, K562_HS30, DLD1_Parental_0h, DLD1_NELFC_0h):
   - Exact (K -> inf) analytical expectation E_unif(d), E_7mer(d), E_9mer(d) over unambiguous gene-body dyads.
   - Reproduces sequence-only artifact: 20 independent 7-mer pseudo-site draws scored vs E_unif(d).
   - Steer 77b oracle-fail proof: 20 independent 7-mer pseudo-site draws scored vs E_7mer(d),
     plus 5 independent 9-mer pseudo-site draws scored vs E_7mer(d) and vs E_9mer(d).
   - Variance-stabilized 200-shift dyad-shift p_FWER (max_on and R_nb) using a 5x 7-mer control pool.
2. EP5a (`Q1` mr=20 across all 4 libraries):
   - `Real - Unif_TxCtrl`, `Real - 7mer_TxCtrl` (two independent control draws for seed stability),
     `Real - 9mer_TxCtrl`, and `ctrl_7mer vs ctrl_7mer_rep2` oracle-fail check.
"""
from __future__ import annotations

import gc
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.signal.windows import dpss

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(REPO_ROOT))

import corduroy
from investigations.corduroy_final_runner import (
    RES_DIR,
    STAGED_DIR,
    TMPL_PATH,
    _hist_around_dyads_fast,
    _load_gencode_gb_masks_only,
    _outer_phi_15_65,
    _proseq_cache_dir_for_split,
    _read_vmhwm_gb,
)
from investigations.corduroy_guard import enforce_corduroy_split_lock, guarded_np_load
from investigations.corduroy_valdev_runner import _load_staged_tsv_split
from investigations.stage_corduroy_final_assets import K_TWINS_CACHE, load_hg38_seqs_for_split, split_chroms_tuple

COMP = str.maketrans("ACGT", "TGCA")
LUT = np.full(256, 4, dtype=np.uint8)
LUT[ord("A")] = 0
LUT[ord("C")] = 1
LUT[ord("G")] = 2
LUT[ord("T")] = 3


def _kmer_codes_for_seq(seq_bytes_u8: np.ndarray, k: int, strand: int) -> tuple[np.ndarray, np.ndarray]:
    """Compute centered strand-oriented k-mer integer codes and valid mask for `seq_bytes_u8`.

    `codes[pos]` is well-defined whenever `valid[pos]` is True (`[pos-h, pos+h]` all in A/C/G/T).
    """
    n = seq_bytes_u8.size
    h = (k - 1) // 2
    valid = np.zeros(n, dtype=bool)
    codes = np.zeros(n, dtype=np.uint32)
    if n < k:
        return codes, valid

    is_n = (seq_bytes_u8 >= 4).astype(np.int32)
    cs_n = np.concatenate((np.zeros(1, dtype=np.int32), np.cumsum(is_n, dtype=np.int32)))
    v_win = (cs_n[k:] - cs_n[:-k]) == 0
    valid[h : n - h] = v_win

    safe = np.where(seq_bytes_u8 < 4, seq_bytes_u8, 0).astype(np.uint32)
    acc = np.zeros(n - k + 1, dtype=np.uint32)
    if strand == 1:
        for j in range(k):
            acc = (acc << 2) | safe[j : n - k + 1 + j]
    else:
        for j in range(k - 1, -1, -1):
            acc = (acc << 2) | (3 - safe[j : n - k + 1 + j])
    codes[h : n - h] = acc
    return codes, valid


def _self_check_kmer() -> None:
    rng = np.random.default_rng(12345)
    bases = np.array(list("ACGT"), dtype="U1")
    seq = "".join(bases[rng.integers(0, 4, size=240)].tolist())
    b = LUT[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
    b2i = {"A": 0, "C": 1, "G": 2, "T": 3}
    for k in (7, 9):
        h = (k - 1) // 2
        c_p, v_p = _kmer_codes_for_seq(b, k, 1)
        c_m, v_m = _kmer_codes_for_seq(b, k, -1)
        for pos in range(h, len(seq) - h):
            assert v_p[pos] and v_m[pos]
            w_p = seq[pos - h : pos + h + 1]
            w_m = w_p[::-1].translate(COMP)
            ref_p = 0
            ref_m = 0
            for ch in w_p:
                ref_p = ref_p * 4 + b2i[ch]
            for ch in w_m:
                ref_m = ref_m * 4 + b2i[ch]
            assert int(c_p[pos]) == ref_p, f"k={k} + strand mismatch at {pos}"
            assert int(c_m[pos]) == ref_m, f"k={k} - strand mismatch at {pos}"


def _build_csr_u32(elig_pos: np.ndarray, elig_codes: np.ndarray, n_states: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    order = np.argsort(elig_codes, kind="mergesort")
    sorted_pos = elig_pos[order].astype(np.int32, copy=False)
    sorted_codes = elig_codes[order]
    counts = np.bincount(sorted_codes, minlength=n_states).astype(np.int64, copy=False)
    starts = np.empty(n_states, dtype=np.int64)
    starts[0] = 0
    if n_states > 1:
        starts[1:] = np.cumsum(counts[:-1])
    return sorted_pos, starts, counts


def _sample_from_csr(
    obs_codes: np.ndarray,
    sorted_pos: np.ndarray,
    starts: np.ndarray,
    counts: np.ndarray,
    rng: np.random.Generator,
    mult: int = 1,
    fallback_codes: np.ndarray | None = None,
    fb_sorted_pos: np.ndarray | None = None,
    fb_starts: np.ndarray | None = None,
    fb_counts: np.ndarray | None = None,
) -> tuple[np.ndarray, int, int]:
    """Sample `mult` matched gene-body positions per event with optional fallback CSR."""
    n_ev = obs_codes.size
    if n_ev == 0:
        return np.empty(0, dtype=np.int64), 0, 0
    cnt = counts[obs_codes]
    ok = cnt > 0
    out_parts = []
    if np.any(ok):
        k_ok = np.repeat(obs_codes[ok], mult) if mult > 1 else obs_codes[ok]
        c_ok = counts[k_ok]
        off = np.floor(rng.random(k_ok.size) * c_ok).astype(np.int64)
        out_parts.append(sorted_pos[starts[k_ok] + off].astype(np.int64))
    n_prim = int(np.sum(ok))
    n_fb = 0
    if (not np.all(ok)) and fallback_codes is not None and fb_sorted_pos is not None:
        rem = ~ok
        fk = fallback_codes[rem]
        fc = fb_counts[fk]
        fok = fc > 0
        if np.any(fok):
            n_fb = int(np.sum(fok))
            fk_ok = np.repeat(fk[fok], mult) if mult > 1 else fk[fok]
            fc_ok = fb_counts[fk_ok]
            foff = np.floor(rng.random(fk_ok.size) * fc_ok).astype(np.int64)
            out_parts.append(fb_sorted_pos[fb_starts[fk_ok] + foff].astype(np.int64))
    if not out_parts:
        return np.empty(0, dtype=np.int64), 0, 0
    res = np.concatenate(out_parts) if len(out_parts) > 1 else out_parts[0]
    res.sort()
    return res, n_prim, n_fb


def _score_hist_vs_expected(obs_c: np.ndarray, exp_c: np.ndarray, s1_ctx: tuple) -> dict:
    taper, t_arr, f_on, e_on, e_sb, e_f0 = s1_ctx
    obs_tot = max(1.0, float(obs_c.sum()))
    exp_tot = max(1.0, float(exp_c.sum()))
    scale = exp_tot / obs_tot
    r_d = (obs_c / np.maximum(exp_c, 1e-9)) * scale
    sig = r_d - 1.0
    det = sig - np.polyval(np.polyfit(t_arr, sig, 2), t_arr)
    w = taper * det
    son = np.abs(w @ e_on) ** 2
    ssb = np.abs(w @ e_sb) ** 2
    max_on = float(np.max(son))
    max_sb = float(np.max(ssb))
    p_star = float(1.0 / f_on[int(np.argmax(son))])
    r_nb = float(max_on / max_sb) if max_sb > 0 else 0.0
    phi = float(np.rad2deg(np.angle(np.conj(complex(w @ e_f0)))))
    return {
        "max_on": max_on,
        "max_sb": max_sb,
        "r_nb": r_nb,
        "p_star_bp": p_star,
        "phi_rate_deg": phi,
        "obs_tot": int(round(obs_tot)),
        "exp_tot_scaled": float(exp_tot),
        "entry_rel": float(obs_c[:73].sum() / max(1e-9, exp_c[:73].sum()) * scale),
        "dyad0_rel": float(obs_c[73] / max(1e-9, exp_c[73]) * scale),
        "exit_rel": float(obs_c[74:].sum() / max(1e-9, exp_c[74:].sum()) * scale),
    }


def main() -> None:
    enforce_corduroy_split_lock("DEV", caller_path=Path(__file__))
    t0 = time.time()
    _self_check_kmer()
    print("[Steer 77 DEV Diagnostic] k-mer revcomp self-check PASSED.", flush=True)

    caller = Path(__file__)
    chroms = split_chroms_tuple("DEV")
    hg38_seqs = load_hg38_seqs_for_split("DEV", chroms)
    seq_lens = {c: len(hg38_seqs[c]) for c in chroms}

    zm = guarded_np_load(K_TWINS_CACHE / "hg38_dev_masks.npz", "DEV", caller_path=caller)
    win147 = {c: zm[f"win_{c}"] for c in chroms}
    del zm
    win501 = {c: corduroy.expand_win147_to_win501(win147[c].astype(np.uint8)) for c in chroms}
    del win147
    gc.collect()

    gb_masks = _load_gencode_gb_masks_only("DEV", chroms, win501)
    gse29 = _load_staged_tsv_split(STAGED_DIR / "human_gse296340_interphase_dev_dyads_shiftm1.tsv.gz", "DEV", chroms, caller)

    dyad_by_c_st: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for c in chroms:
        dy = gse29[c]
        p_in = gb_masks[1][c][dy]
        m_in = gb_masks[-1][c][dy]
        ok = p_in ^ m_in
        dyad_by_c_st[c] = (dy[ok], np.where(p_in[ok], 1, -1).astype(np.int8))
    del gse29

    pc_dir = _proseq_cache_dir_for_split("DEV")
    z89 = guarded_np_load(pc_dir / "proseq_gse89230_dev.npz", "DEV", caller_path=caller)
    z144 = guarded_np_load(pc_dir / "proseq_gse144786_dev.npz", "DEV", caller_path=caller)
    libs: dict[str, tuple[dict[str, np.ndarray], dict[str, np.ndarray]]] = {
        "K562_NHS": ({c: z89[f"PROseq_NHS_Elongating__{c}__p"] for c in chroms}, {c: z89[f"PROseq_NHS_Elongating__{c}__s"] for c in chroms}),
        "K562_HS30": ({c: z89[f"PROseq_HS30_Elongating__{c}__p"] for c in chroms}, {c: z89[f"PROseq_HS30_Elongating__{c}__s"] for c in chroms}),
        "DLD1_Parental_0h": ({c: z144[f"DLD1_Parental_0h__ge2__el__{c}__p"] for c in chroms}, {c: z144[f"DLD1_Parental_0h__ge2__el__{c}__s"] for c in chroms}),
        "DLD1_NELFC_0h": ({c: z144[f"DLD1_NELFC_0h__ge2__el__{c}__p"] for c in chroms}, {c: z144[f"DLD1_NELFC_0h__ge2__el__{c}__s"] for c in chroms}),
    }
    del z89, z144

    lib_names = tuple(libs.keys())
    n_p7 = 20
    n_p9 = 5

    # Accumulators
    exp_unif_exact = {lb: np.zeros(147, dtype=np.float64) for lb in lib_names}
    exp_7mer_exact = {lb: np.zeros(147, dtype=np.float64) for lb in lib_names}
    exp_9mer_exact = {lb: np.zeros(147, dtype=np.float64) for lb in lib_names}
    hist_pseudo7 = {lb: np.zeros((n_p7, 147), dtype=np.float64) for lb in lib_names}
    hist_pseudo9 = {lb: np.zeros((n_p9, 147), dtype=np.float64) for lb in lib_names}

    match_stats = {lb: {"n_raw": 0, "n_in_gb": 0, "n_7mer_ok": 0, "n_9mer_ok": 0, "n_9mer_fb7": 0} for lb in lib_names}

    # Controls stored per-library for EP5a (1x) and 5b dyad shifts (5x)
    ctrl_unif = {lb: ({}, {}) for lb in lib_names}
    ctrl_7mer = {lb: ({}, {}) for lb in lib_names}
    ctrl_7mer_r2 = {lb: ({}, {}) for lb in lib_names}
    ctrl_9mer = {lb: ({}, {}) for lb in lib_names}
    ctrl_7mer_5x = {lb: ({}, {}) for lb in lib_names}

    rng = np.random.default_rng(20262377)
    d_grid = np.arange(-73, 74, dtype=np.int64)[None, :]

    for c in chroms:
        tc0 = time.time()
        sb = np.frombuffer(hg38_seqs[c].encode("ascii"), dtype=np.uint8)
        b = LUT[sb]
        del sb

        dy_c, dst_c = dyad_by_c_st[c]
        c_u_p, c_u_s = {lb: [] for lb in lib_names}, {lb: [] for lb in lib_names}
        c_7_p, c_7_s = {lb: [] for lb in lib_names}, {lb: [] for lb in lib_names}
        c_7r2_p, c_7r2_s = {lb: [] for lb in lib_names}, {lb: [] for lb in lib_names}
        c_9_p, c_9_s = {lb: [] for lb in lib_names}, {lb: [] for lb in lib_names}
        c_7_5x_p, c_7_5x_s = {lb: [] for lb in lib_names}, {lb: [] for lb in lib_names}

        for s_val in (1, -1):
            k7, v7 = _kmer_codes_for_seq(b, 7, s_val)
            k9, v9 = _kmer_codes_for_seq(b, 9, s_val)
            elig_mask = gb_masks[s_val][c] & v7 & v9
            elig_pos = np.flatnonzero(elig_mask).astype(np.int32)
            n_elig = elig_pos.size
            if n_elig == 0:
                del k7, v7, k9, v9, elig_mask
                continue

            # Build CSR one k at a time if needed; both u32/i32 fit well under cap
            sp7, st7, cnt7 = _build_csr_u32(elig_pos, k7[elig_pos], 16384)
            sp9, st9, cnt9 = _build_csr_u32(elig_pos, k9[elig_pos], 262144)

            dy_s = np.sort(dy_c[dst_c == s_val])

            for lb in lib_names:
                pa = libs[lb][0][c]
                sa = libs[lb][1][c]
                pa_s = pa[sa == s_val]
                match_stats[lb]["n_raw"] += int(pa_s.size)
                if pa_s.size == 0:
                    continue
                in_gb = elig_mask[pa_s]
                pa_s = pa_s[in_gb]
                match_stats[lb]["n_in_gb"] += int(pa_s.size)
                if pa_s.size == 0:
                    continue

                obs_k7 = k7[pa_s]
                obs_k9 = k9[pa_s]
                ok7_m = cnt7[obs_k7] > 0
                ok9_m = cnt9[obs_k9] > 0
                match_stats[lb]["n_7mer_ok"] += int(np.sum(ok7_m))
                match_stats[lb]["n_9mer_ok"] += int(np.sum(ok9_m))

                # 1. Exact analytical expectations E(d) over unambiguous gene-body dyads
                n_ev = pa_s.size
                n_obs7 = np.bincount(obs_k7, minlength=16384).astype(np.float64)
                n_obs9 = np.bincount(obs_k9, minlength=262144).astype(np.float64)
                w_unif = float(n_ev) / float(n_elig)
                w7 = np.where(cnt7 > 0, n_obs7 / np.maximum(cnt7, 1), 0.0)
                # For rare 9-mers absent in gene bodies, assign 7-mer baseline weight (0 contribution from n_obs9=0 anyway since obs is in elig!)
                w9 = np.where(cnt9 > 0, n_obs9 / np.maximum(cnt9, 1), 0.0)

                if dy_s.size > 0:
                    for b0 in range(0, dy_s.size, 25000):
                        sub_dy = dy_s[b0 : b0 + 25000]
                        pgrid = sub_dy[:, None] + s_val * d_grid
                        mgrid = gb_masks[s_val][c][pgrid]
                        # Also require valid k-mer codes inside gene body (elig_mask)
                        mvalid = elig_mask[pgrid]
                        exp_unif_exact[lb] += np.sum(mgrid, axis=0, dtype=np.float64) * w_unif
                        exp_7mer_exact[lb] += np.sum(np.where(mvalid, w7[k7[pgrid]], 0.0), axis=0)
                        exp_9mer_exact[lb] += np.sum(np.where(mvalid, w9[k9[pgrid]], 0.0), axis=0)

                # 2. Sample controls for EP5a + 5b dyad shifts
                ru = elig_pos[rng.integers(0, n_elig, size=n_ev)].astype(np.int64)
                ru.sort()
                c_u_p[lb].append(ru)
                c_u_s[lb].append(np.full(ru.size, s_val, dtype=np.int8))

                r7, _, _ = _sample_from_csr(obs_k7, sp7, st7, cnt7, rng, mult=1)
                c_7_p[lb].append(r7)
                c_7_s[lb].append(np.full(r7.size, s_val, dtype=np.int8))

                r7_2, _, _ = _sample_from_csr(obs_k7, sp7, st7, cnt7, rng, mult=1)
                c_7r2_p[lb].append(r7_2)
                c_7r2_s[lb].append(np.full(r7_2.size, s_val, dtype=np.int8))

                r9, _, nfb9 = _sample_from_csr(
                    obs_k9, sp9, st9, cnt9, rng, mult=1, fallback_codes=obs_k7, fb_sorted_pos=sp7, fb_starts=st7, fb_counts=cnt7
                )
                match_stats[lb]["n_9mer_fb7"] += nfb9
                c_9_p[lb].append(r9)
                c_9_s[lb].append(np.full(r9.size, s_val, dtype=np.int8))

                r7_5x, _, _ = _sample_from_csr(obs_k7, sp7, st7, cnt7, rng, mult=5)
                c_7_5x_p[lb].append(r7_5x)
                c_7_5x_s[lb].append(np.full(r7_5x.size, s_val, dtype=np.int8))

                # 3. 20 pseudo-7mer and 5 pseudo-9mer draws -> immediately histogram around dy_s
                if dy_s.size > 0:
                    one_dy = {c: (dy_s, np.full(dy_s.size, s_val, dtype=np.int8))}
                    for di in range(n_p7):
                        dp, _, _ = _sample_from_csr(obs_k7, sp7, st7, cnt7, rng, mult=1)
                        hist_pseudo7[lb][di] += _hist_around_dyads_fast(
                            one_dy, {c: dp}, {c: np.full(dp.size, s_val, dtype=np.int8)}, seq_lens, (c,)
                        )
                    for di in range(n_p9):
                        dp9, _, _ = _sample_from_csr(
                            obs_k9, sp9, st9, cnt9, rng, mult=1, fallback_codes=obs_k7, fb_sorted_pos=sp7, fb_starts=st7, fb_counts=cnt7
                        )
                        hist_pseudo9[lb][di] += _hist_around_dyads_fast(
                            one_dy, {c: dp9}, {c: np.full(dp9.size, s_val, dtype=np.int8)}, seq_lens, (c,)
                        )

            del k7, v7, k9, v9, sp7, st7, cnt7, sp9, st9, cnt9, elig_pos, elig_mask
            gc.collect()

        for lb in lib_names:
            for dst_d, tmp_p, tmp_s in (
                (ctrl_unif[lb], c_u_p[lb], c_u_s[lb]),
                (ctrl_7mer[lb], c_7_p[lb], c_7_s[lb]),
                (ctrl_7mer_r2[lb], c_7r2_p[lb], c_7r2_s[lb]),
                (ctrl_9mer[lb], c_9_p[lb], c_9_s[lb]),
                (ctrl_7mer_5x[lb], c_7_5x_p[lb], c_7_5x_s[lb]),
            ):
                if tmp_p:
                    pa_c = np.concatenate(tmp_p)
                    sa_c = np.concatenate(tmp_s)
                    oi = np.lexsort((sa_c, pa_c))
                    dst_d[0][c], dst_d[1][c] = pa_c[oi], sa_c[oi]
                else:
                    dst_d[0][c] = np.empty(0, dtype=np.int64)
                    dst_d[1][c] = np.empty(0, dtype=np.int8)

        del b
        gc.collect()
        print(f"  Processed {c} exact analytics + matched controls in {time.time() - tc0:.1f}s (VmHWM={_read_vmhwm_gb():.2f} GB)", flush=True)

    # Free gb_masks before running shift loop and building TranslationalIndex
    del gb_masks
    gc.collect()

    # S1 context for EP5b
    taper = dpss(147, 1.0, Kmax=1)[0]
    t_arr = np.arange(-73, 74, dtype=np.float64)
    f_on = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
    f_sb = np.concatenate([np.linspace(1.0 / 9.0, 1.0 / 7.5, 25), np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)])
    s1_ctx = (
        taper,
        t_arr,
        f_on,
        np.exp(-2j * np.pi * np.outer(t_arr, f_on)),
        np.exp(-2j * np.pi * np.outer(t_arr, f_sb)),
        np.exp(-2j * np.pi * t_arr / 10.3),
    )

    ep5b_out: dict = {}
    n_shifts = 200
    print("\n=== EP5b DIAGNOSTICS (Exact E(d) + 20 7-mer Oracle-Fail + 200 Dyad Shifts) ===", flush=True)
    for lb in lib_names:
        pd_a, sd_a = libs[lb]
        obs_c = _hist_around_dyads_fast(dyad_by_c_st, pd_a, sd_a, seq_lens, chroms)
        m_unif = _score_hist_vs_expected(obs_c, exp_unif_exact[lb], s1_ctx)
        m_7mer = _score_hist_vs_expected(obs_c, exp_7mer_exact[lb], s1_ctx)
        m_9mer = _score_hist_vs_expected(obs_c, exp_9mer_exact[lb], s1_ctx)

        # 20 pseudo-7mer draws vs E_unif_exact & E_7mer_exact
        p7_vs_unif = [_score_hist_vs_expected(hist_pseudo7[lb][di], exp_unif_exact[lb], s1_ctx) for di in range(n_p7)]
        p7_vs_7mer = [_score_hist_vs_expected(hist_pseudo7[lb][di], exp_7mer_exact[lb], s1_ctx) for di in range(n_p7)]
        p9_vs_7mer = [_score_hist_vs_expected(hist_pseudo9[lb][di], exp_7mer_exact[lb], s1_ctx) for di in range(n_p9)]
        p9_vs_9mer = [_score_hist_vs_expected(hist_pseudo9[lb][di], exp_9mer_exact[lb], s1_ctx) for di in range(n_p9)]

        def _rule_pass(d: dict) -> bool:
            return bool(d["r_nb"] >= 2.0 and (10.0 <= d["p_star_bp"] <= 10.6))

        # 200 dyad shifts vs 5x 7-mer control pool
        e5x_p, e5x_s = ctrl_7mer_5x[lb]
        exp_5x = _hist_around_dyads_fast(dyad_by_c_st, e5x_p, e5x_s, seq_lens, chroms)
        obs_vs_5x = _score_hist_vs_expected(obs_c, exp_5x, s1_ctx)
        cnt_mon = 0
        cnt_rnb = 0
        for _ in range(n_shifts):
            sh_map = {c: int(rng.choice([-1, 1]) * rng.integers(250, 501)) for c in chroms}
            osh = _hist_around_dyads_fast(dyad_by_c_st, pd_a, sd_a, seq_lens, chroms, shift_map=sh_map)
            esh = _hist_around_dyads_fast(dyad_by_c_st, e5x_p, e5x_s, seq_lens, chroms, shift_map=sh_map)
            dsh = _score_hist_vs_expected(osh, esh, s1_ctx)
            if dsh["max_on"] >= obs_vs_5x["max_on"] - 1e-12:
                cnt_mon += 1
            if dsh["r_nb"] >= obs_vs_5x["r_nb"] - 1e-12:
                cnt_rnb += 1
        p_sh_mon = float((cnt_mon + 1) / (n_shifts + 1))
        p_sh_rnb = float((cnt_rnb + 1) / (n_shifts + 1))

        # Empirical p comparing Observed vs 20 pseudo-7mer draws (on E_7mer_exact)
        p_emp_mon = float((sum(1 for d in p7_vs_7mer if d["max_on"] >= m_7mer["max_on"] - 1e-12) + 1) / (n_p7 + 1))
        p_emp_rnb = float((sum(1 for d in p7_vs_7mer if d["r_nb"] >= m_7mer["r_nb"] - 1e-12) + 1) / (n_p7 + 1))

        ep5b_out[lb] = {
            "match_stats": match_stats[lb],
            "obs_vs_unif_exact": m_unif,
            "obs_vs_7mer_exact": {**m_7mer, "passes_rnb2_period": _rule_pass(m_7mer), "p_emp_vs_20_pseudo7_max_on": p_emp_mon, "p_emp_vs_20_pseudo7_r_nb": p_emp_rnb},
            "obs_vs_9mer_exact": {**m_9mer, "passes_rnb2_period": _rule_pass(m_9mer)},
            "obs_vs_7mer_5x_shifts_200": {**obs_vs_5x, "p_shift_max_on": p_sh_mon, "p_shift_r_nb": p_sh_rnb},
            "oracle_20_pseudo7_vs_unif_exact": {
                "n_pass_rnb2_period": sum(_rule_pass(d) for d in p7_vs_unif),
                "median_r_nb": float(np.median([d["r_nb"] for d in p7_vs_unif])),
                "median_max_on": float(np.median([d["max_on"] for d in p7_vs_unif])),
            },
            "oracle_20_pseudo7_vs_7mer_exact": {
                "n_pass_rnb2_period": sum(_rule_pass(d) for d in p7_vs_7mer),
                "median_r_nb": float(np.median([d["r_nb"] for d in p7_vs_7mer])),
                "max_r_nb": float(np.max([d["r_nb"] for d in p7_vs_7mer])),
                "median_max_on": float(np.median([d["max_on"] for d in p7_vs_7mer])),
                "max_max_on": float(np.max([d["max_on"] for d in p7_vs_7mer])),
            },
            "leakage_5_pseudo9_vs_7mer_exact": {
                "n_pass_rnb2_period": sum(_rule_pass(d) for d in p9_vs_7mer),
                "median_r_nb": float(np.median([d["r_nb"] for d in p9_vs_7mer])),
                "max_r_nb": float(np.max([d["r_nb"] for d in p9_vs_7mer])),
            },
            "oracle_5_pseudo9_vs_9mer_exact": {
                "n_pass_rnb2_period": sum(_rule_pass(d) for d in p9_vs_9mer),
                "max_r_nb": float(np.max([d["r_nb"] for d in p9_vs_9mer])),
            },
        }
        print(
            f"  5b {lb:16s} | Unif: R={m_unif['r_nb']:5.2f} P*={m_unif['p_star_bp']:.2f} "
            f"| 7merExact: R={m_7mer['r_nb']:5.2f} on={m_7mer['max_on']:.5f} P*={m_7mer['p_star_bp']:.2f} "
            f"(20p7_vs_unif={ep5b_out[lb]['oracle_20_pseudo7_vs_unif_exact']['n_pass_rnb2_period']}/20; "
            f"20p7_vs_7mer={ep5b_out[lb]['oracle_20_pseudo7_vs_7mer_exact']['n_pass_rnb2_period']}/20 maxR={ep5b_out[lb]['oracle_20_pseudo7_vs_7mer_exact']['max_r_nb']:.2f}) "
            f"| 5x_sh(200) p_mon={p_sh_mon:.3f} p_rnb={p_sh_rnb:.3f} "
            f"| 9merExact: R={m_9mer['r_nb']:5.2f} on={m_9mer['max_on']:.5f}",
            flush=True,
        )

    del ctrl_7mer_5x, dyad_by_c_st
    gc.collect()

    print("\n=== EP5a DIAGNOSTICS (Steer 77d: Q1 mr=20 vs Unif, 7-mer, 9-mer & Oracle-Fail) ===", flush=True)
    tmpl = json.loads(TMPL_PATH.read_text(encoding="utf-8"))["template"]
    idx = corduroy.TranslationalIndex(hg38_seqs, win501)
    del hg38_seqs, win501
    gc.collect()

    ep5a_out: dict = {}
    scan_kw = dict(template=tmpl, mask_radius=20, thin_bp=200, max_events=150_000, k_twins=8, n_perm=999, n_boot=200, seed=42)
    for lb in lib_names:
        pd_a, sd_a = libs[lb]
        sc_real = idx.scan(pd_a, strands_by_c=sd_a, **scan_kw)
        cmp_unif = idx.compare_pair(pd_a, ctrl_unif[lb][0], strands_a=sd_a, strands_b=ctrl_unif[lb][1], **scan_kw)
        cmp_7m1 = idx.compare_pair(pd_a, ctrl_7mer[lb][0], strands_a=sd_a, strands_b=ctrl_7mer[lb][1], **scan_kw)
        cmp_7m2 = idx.compare_pair(pd_a, ctrl_7mer_r2[lb][0], strands_a=sd_a, strands_b=ctrl_7mer_r2[lb][1], **scan_kw)
        cmp_9m = idx.compare_pair(pd_a, ctrl_9mer[lb][0], strands_a=sd_a, strands_b=ctrl_9mer[lb][1], **scan_kw)
        cmp_oracle = idx.compare_pair(
            ctrl_7mer[lb][0], ctrl_7mer_r2[lb][0], strands_a=ctrl_7mer[lb][1], strands_b=ctrl_7mer_r2[lb][1], **scan_kw
        )
        sc_c7 = idx.scan(ctrl_7mer[lb][0], strands_by_c=ctrl_7mer[lb][1], **scan_kw)
        sc_c9 = idx.scan(ctrl_9mer[lb][0], strands_by_c=ctrl_9mer[lb][1], **scan_kw)

        def _pack_cmp(cm: dict) -> dict:
            d = cm["p_coh_cmf_diff"]
            return {"n_a": int(cm["n_matched_a"]), "n_b": int(cm["n_matched_b"]), **d}

        ep5a_out[lb] = {
            "real_q1_p_coh_cmf": sc_real["q1"]["p_coh_core_minus_flank"],
            "real_q1_on_minus_sb": sc_real["q1"]["coh_on_minus_sb_core"],
            "real_phi_outer": _outer_phi_15_65(sc_real),
            "ctrl7_q1_p_coh_cmf": sc_c7["q1"]["p_coh_core_minus_flank"],
            "ctrl9_q1_p_coh_cmf": sc_c9["q1"]["p_coh_core_minus_flank"],
            "real_minus_unif": _pack_cmp(cmp_unif),
            "real_minus_7mer_rep1": _pack_cmp(cmp_7m1),
            "real_minus_7mer_rep2": _pack_cmp(cmp_7m2),
            "real_minus_9mer": _pack_cmp(cmp_9m),
            "oracle_7mer1_minus_7mer2": _pack_cmp(cmp_oracle),
        }
        du, d71, d72, d9, dor = (
            cmp_unif["p_coh_cmf_diff"],
            cmp_7m1["p_coh_cmf_diff"],
            cmp_7m2["p_coh_cmf_diff"],
            cmp_9m["p_coh_cmf_diff"],
            cmp_oracle["p_coh_cmf_diff"],
        )
        print(
            f"  5a {lb:16s} | Unif={du['estimate']:+.5f} (P={du['p_two_sided']:.4f}) "
            f"| 7m_r1={d71['estimate']:+.5f} {d71['ci95']} (P={d71['p_two_sided']:.4f}) "
            f"| 7m_r2={d72['estimate']:+.5f} (P={d72['p_two_sided']:.4f}) "
            f"| 9m={d9['estimate']:+.5f} (P={d9['p_two_sided']:.4f}) "
            f"| Oracle(7m1-7m2)={dor['estimate']:+.5f} (P={dor['p_two_sided']:.3f})",
            flush=True,
        )

    out_p = RES_DIR / "pass23_steer77_proseq_seqctrl_dev.json"
    payload = {
        "meta": {
            "split": "DEV",
            "chroms": list(chroms),
            "elapsed_sec": time.time() - t0,
            "peak_vmhwm_gb": _read_vmhwm_gb(),
        },
        "endpoint_5a_seqctrl": ep5a_out,
        "endpoint_5b_seqctrl": ep5b_out,
    }
    RES_DIR.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\n[COMPLETE] Wrote {out_p} in {payload['meta']['elapsed_sec']:.1f}s (VmHWM={payload['meta']['peak_vmhwm_gb']:.2f} GB)", flush=True)


if __name__ == "__main__":
    main()
