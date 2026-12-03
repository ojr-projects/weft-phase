#!/usr/bin/env python3
"""CP1 Gate G1.A — Claim (A): Direct Closure of WEFT v1 Steer 9 (Human DEV Only).

Tests on locked human DEV autosomes (is_vault_final first-line guard everywhere):
  - Gating signature: SBS17b (271,779 thinned muts, 284 donors, Kish N_donors,eff = 74.06)
  - Descriptive secondary arm: SBS28 (7,792 thinned muts, 6 donors, Kish N_donors,eff = 1.40;
    per-donor breakdown + pooled; 0 open-access SBS17b=0 tumours as documented in CP0)
  - Primary dyads: GSE296340 HeLa S3 interphase chemical (1,230,816 thinned dyads)
  - Sensitivity dyads: GSE296340 metaphase (1,181,865) & shared +/-2 bp (208,444)
  - Descriptive comparator: GSE36979 human MNase (876,926)

Implements ROADMAP.md §3 G1.A + Carry-Forward #2 + Pass 5 Condition 3 verbatim:
  - (A1) Fresh mutation-anchored WW-SS S1(f) yielding phi_mut-flank,WW(f0), estimated
    strictly from mutations > 73 bp from every primary A2 dyad (with full-DEV also reported),
    plus donor-blocked permutation vs. trinucleotide-matched local control bases (+/-500 bp, >=200 bp).
  - (A2) Context-normalized mutation rate r(d) = O(d)/E(d) (d in [-73,+73]) using exact
    64-trinucleotide donor-stratified expected counts E(d), S1^mut(f), R_nb, Delta_nb,
    phi_pred = phi_dyad,WW - phi_mut-flank,WW (mod 2*pi), unique 0-deg test |wrap(phi_rate - phi_pred)| <= 30 deg,
    A_rot = Re[Z_rate(f0) exp(+i phi_pred)], 1,000 macro-block dyad-shift permutations
    (delta in [250, 500] bp, reporting exact observed vs. shifted in-window mutation counts per Condition 3!),
    and 1,000 donor-cluster bootstraps for 95% CIs on Delta_nb and A_rot.

Writes:
  - results/cp1_g1a_claimA.json
  - results/fig_cp1_g1a_claimA_overlay.png (Stipulation-S1 overlay plot)
"""
from __future__ import annotations

import gzip
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from cp1_g10_positive_control import load_staged_tsv
from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    channel_signals,
    encode_seqs,
    is_vault_final,
    narrowband_metrics,
    s1_coeffs,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
STAGED_DIR = DATA_DIR / "staged"
RES_DIR = REPO_ROOT / "results"


def wrap_deg(deg: float) -> float:
    return float((deg + 180.0) % 360.0 - 180.0)


def load_somatic_dev(path: Path) -> dict[str, dict[str, tuple[np.ndarray, np.ndarray]]]:
    """Return {sig: {chrom: (pos0_sorted, donor_idx_arr)}} and donor name list per sig."""
    by_sig_raw: dict[str, dict[str, list[tuple[int, str]]]] = {
        "SBS17b": {c: [] for c in DEV_SETS["human"]},
        "SBS28": {c: [] for c in DEV_SETS["human"]},
    }
    with gzip.open(path, "rt", encoding="ascii") as fh:
        next(fh)  # header
        for line in fh:
            p = line.rstrip("\n").split("\t")
            sig, c, pos0, donor = p[0], p[1], int(p[2]), p[3]
            if is_vault_final("human", c):  # VERY FIRST GUARD
                continue
            if sig not in by_sig_raw or c not in by_sig_raw[sig]:
                continue
            by_sig_raw[sig][c].append((pos0, donor))

    out = {}
    for sig, cdict in by_sig_raw.items():
        donors = sorted({d for lst in cdict.values() for _, d in lst})
        d_to_i = {d: i for i, d in enumerate(donors)}
        chrom_data = {}
        for c, lst in cdict.items():
            lst.sort(key=lambda x: x[0])
            pos_a = np.array([x[0] for x in lst], dtype=np.int64)
            don_a = np.array([d_to_i[x[1]] for x in lst], dtype=np.int32)
            chrom_data[c] = (pos_a, don_a)
        out[sig] = {"donors": donors, "by_chrom": chrom_data}
    return out


def compute_dyad_ww_and_ctx64(
    dev_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
) -> tuple[np.ndarray, np.ndarray, complex, float, np.ndarray]:
    """Compute:
      - mean WW-SS profile (146,)
      - S1 complex mean Z_dyad,WW across ALL_FREQS (63,)
      - Z_dyad,WW at f0 & phi_dyad,WW (deg)
      - exact 64-trinucleotide count matrix M_dyad (64, 147) across all dyads at d in [-73, +73]
    """
    F = ALL_FREQS.size
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))
    ww_sum = np.zeros(146, dtype=np.float64)
    z_sum = np.zeros(F, dtype=np.complex128)
    m_ctx = np.zeros((64, 147), dtype=np.int64)
    n_tot = 0
    bs = 40000
    for c in sorted(dyads_by_c.keys()):
        if is_vault_final("human", c):  # VERY FIRST GUARD (Steer 20i)
            continue
        pos_a = dyads_by_c[c]
        if pos_a.size == 0:
            continue
        s = dev_seqs[c]
        L_c = len(s)
        # Need [p-74, p+74] (len 149) for 3-mers centered at every d in [-73, +73]
        ok = (pos_a >= 74) & (pos_a < L_c - 75)
        pos_a = pos_a[ok]
        n = pos_a.size
        n_tot += n
        for st in range(0, n, bs):
            en = min(st + bs, n)
            p_sub = pos_a[st:en]
            codes149 = encode_seqs([s[int(p) - 74 : int(p) + 75] for p in p_sub])
            codes147 = codes149[:, 1:148]
            ww, t_ww = channel_signals(codes147)["WW-SS"]
            ww_sum += ww.sum(axis=0)
            z_sum += s1_coeffs(ww, t_ww, ALL_FREQS, detrend=True).sum(axis=0)
            # 64-trinucleotide index at each offset d in 0..146: codes149[:, d]*16 + codes149[:, d+1]*4 + codes149[:, d+2]
            c0, c1, c2 = codes149[:, :-2], codes149[:, 1:-1], codes149[:, 2:]
            ok3 = (c0 < 4) & (c1 < 4) & (c2 < 4)
            tri = np.where(ok3, c0 * 16 + c1 * 4 + c2, 64)
            for d_i in range(147):
                col = tri[:, d_i]
                bc = np.bincount(col[col < 64], minlength=64)
                m_ctx[:, d_i] += bc

    ww_mean = ww_sum / max(n_tot, 1)
    z_mean = z_sum / max(n_tot, 1)
    z_f0 = complex(z_mean[f0_idx])
    phi_dyad_deg = wrap_deg(float(np.degrees(-np.angle(z_f0))))
    return ww_mean, z_mean, z_f0, phi_dyad_deg, m_ctx


def run_a1_flank_periodicity(
    dev_seqs: dict[str, str],
    sig_data: dict,
    primary_dyads_by_c: dict[str, np.ndarray],
    n_perm: int = 1000,
    seed: int = 1101,
) -> dict:
    """A1: Fresh mutation-anchored WW-SS S1(f) on DEV:
      - Primary phi_mut-flank,WW strictly from mutations > 73 bp away from every A2 primary dyad (Carry-Forward #2)
      - Full-DEV estimate also reported
      - Donor-blocked permutation vs. exact trinucleotide-matched local control bases (+/-500 bp, >=200 bp away)
    """
    rng = np.random.default_rng([2026, 12, 3, seed])
    n_donors = len(sig_data["donors"])
    F = ALL_FREQS.size
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))

    # Accumulate per-donor sums for off-dyad (>73 bp), full-DEV, and matched local controls
    d_n_off = np.zeros(n_donors, dtype=np.float64)
    d_zr_off = np.zeros((n_donors, F), dtype=np.float64)
    d_zi_off = np.zeros((n_donors, F), dtype=np.float64)
    d_zr_ctrl = np.zeros((n_donors, F), dtype=np.float64)
    d_zi_ctrl = np.zeros((n_donors, F), dtype=np.float64)

    d_n_all = np.zeros(n_donors, dtype=np.float64)
    d_zr_all = np.zeros((n_donors, F), dtype=np.float64)
    d_zi_all = np.zeros((n_donors, F), dtype=np.float64)
    ww_off_sum = np.zeros(146, dtype=np.float64)
    ww_ctrl_sum = np.zeros(146, dtype=np.float64)

    for c in sorted(DEV_SETS["human"]):
        if is_vault_final("human", c):  # VERY FIRST GUARD (Steer 20i)
            continue
        pos_a, don_a = sig_data["by_chrom"][c]
        if pos_a.size == 0:
            continue
        s = dev_seqs[c]
        L_c = len(s)
        dy = primary_dyads_by_c[c]
        # Determine which mutations lie > 73 bp from every primary A2 dyad
        if dy.size > 0:
            idx = np.searchsorted(dy, pos_a)
            d_l = np.where(idx > 0, pos_a - dy[np.maximum(idx - 1, 0)], 10**9)
            d_r = np.where(idx < dy.size, dy[np.minimum(idx, dy.size - 1)] - pos_a, 10**9)
            is_off = np.minimum(d_l, d_r) > 73
        else:
            is_off = np.ones(pos_a.size, dtype=np.bool_)

        ok_bounds = (pos_a >= 600) & (pos_a < L_c - 600)
        valid_i = np.flatnonzero(ok_bounds)
        if valid_i.size == 0:
            continue

        # Process in batches
        bs = 20000
        for st in range(0, valid_i.size, bs):
            vi = valid_i[st : st + bs]
            p_sub = pos_a[vi]
            d_sub = don_a[vi]
            off_sub = is_off[vi]
            seqs_m = []
            keep_m = []
            for k, p in enumerate(p_sub):
                sub = s[int(p) - 73 : int(p) + 74]
                if "N" not in sub:
                    seqs_m.append(sub)
                    keep_m.append(k)
            if not seqs_m:
                continue
            km = np.array(keep_m, dtype=np.int64)
            p_k, d_k, off_k = p_sub[km], d_sub[km], off_sub[km]
            codes = encode_seqs(seqs_m)
            ww, t_ww = channel_signals(codes)["WW-SS"]
            z = s1_coeffs(ww, t_ww, ALL_FREQS, detrend=True)

            np.add.at(d_n_all, d_k, 1.0)
            np.add.at(d_zr_all, d_k, z.real)
            np.add.at(d_zi_all, d_k, z.imag)

            # For off-dyad (>73 bp) mutations, also find a trinucleotide-matched local control base in [-500,-200] U [+200,+500]
            off_idx = np.flatnonzero(off_k)
            if off_idx.size > 0:
                ctrl_seqs = []
                ctrl_keep = []
                for oi in off_idx:
                    p = int(p_k[oi])
                    tri = s[p - 1 : p + 2]
                    # Search outward from random offset in [200..500] on random side
                    found = None
                    side = 1 if rng.random() < 0.5 else -1
                    for sgn in (side, -side):
                        seg = s[p + 200 : p + 501] if sgn == 1 else s[p - 500 : p - 199]
                        rel = seg.find(tri)
                        if rel >= 0:
                            cp = (p + 200 + rel + 1) if sgn == 1 else (p - 500 + rel + 1)
                            csub = s[cp - 73 : cp + 74]
                            if len(csub) == 147 and "N" not in csub:
                                found = csub
                                break
                    if found is not None:
                        ctrl_seqs.append(found)
                        ctrl_keep.append(oi)
                if ctrl_keep:
                    ck = np.array(ctrl_keep, dtype=np.int64)
                    c_codes = encode_seqs(ctrl_seqs)
                    c_ww, t_ww = channel_signals(c_codes)["WW-SS"]
                    c_z = s1_coeffs(c_ww, t_ww, ALL_FREQS, detrend=True)
                    d_ck = d_k[ck]
                    np.add.at(d_n_off, d_ck, 1.0)
                    np.add.at(d_zr_off, d_ck, z[ck].real)
                    np.add.at(d_zi_off, d_ck, z[ck].imag)
                    np.add.at(d_zr_ctrl, d_ck, c_z.real)
                    np.add.at(d_zi_ctrl, d_ck, c_z.imag)
                    ww_off_sum += ww[ck].sum(axis=0)
                    ww_ctrl_sum += c_ww.sum(axis=0)

    n_off = max(d_n_off.sum(), 1.0)
    n_all = max(d_n_all.sum(), 1.0)
    z_off = (d_zr_off.sum(0) + 1j * d_zi_off.sum(0)) / n_off
    z_ctrl = (d_zr_ctrl.sum(0) + 1j * d_zi_ctrl.sum(0)) / n_off
    z_all = (d_zr_all.sum(0) + 1j * d_zi_all.sum(0)) / n_all

    s1_off = np.abs(z_off) ** 2
    s1_ctrl = np.abs(z_ctrl) ** 2
    s1_diff = s1_off - s1_ctrl
    p_star = float(1.0 / ON_FREQS[int(np.argmax(s1_diff[:N_ON]))])
    r_nb, d_nb = narrowband_metrics(s1_diff[:N_ON], s1_diff[N_ON:])

    # Donor-blocked Rademacher permutation of mutation vs matched local control flanks (1,000 perms)
    obs_max = float(s1_diff[:N_ON].max())
    fl = (rng.random((n_perm, n_donors)) < 0.5).astype(np.float64)
    nf = 1.0 - fl
    p_s1 = (
        ((nf @ d_zr_off[:, :N_ON] + fl @ d_zr_ctrl[:, :N_ON]) / n_off) ** 2
        + ((nf @ d_zi_off[:, :N_ON] + fl @ d_zi_ctrl[:, :N_ON]) / n_off) ** 2
        - ((nf @ d_zr_ctrl[:, :N_ON] + fl @ d_zr_off[:, :N_ON]) / n_off) ** 2
        - ((nf @ d_zi_ctrl[:, :N_ON] + fl @ d_zi_off[:, :N_ON]) / n_off) ** 2
    )
    p_fwer = float((np.sum(p_s1.max(axis=1) >= obs_max) + 1) / (n_perm + 1))

    phi_off_deg = wrap_deg(float(np.degrees(-np.angle(z_off[f0_idx]))))
    phi_all_deg = wrap_deg(float(np.degrees(-np.angle(z_all[f0_idx]))))

    return {
        "n_mut_off_dyad_gt73bp": int(n_off),
        "n_mut_all_dev": int(n_all),
        "P_star_off_dyad_bp": round(p_star, 4),
        "S1_off_dyad_max_ON": round(float(s1_off[:N_ON].max()), 7),
        "S1_local_ctrl_max_ON": round(float(s1_ctrl[:N_ON].max()), 7),
        "R_nb_A1_diff": round(float(r_nb), 3),
        "Delta_nb_A1_diff": round(float(d_nb), 7),
        "p_FWER_donor_perm_1000": round(p_fwer, 5),
        "phi_mut_flank_WW_off_dyad_deg": round(phi_off_deg, 2),
        "phi_mut_flank_WW_all_dev_deg": round(phi_all_deg, 2),
        "amp_Z_off_dyad_f0": round(float(np.abs(z_off[f0_idx])), 6),
        "amp_Z_all_dev_f0": round(float(np.abs(z_all[f0_idx])), 6),
    }


def _count_offsets_by_donor(
    dyads_by_c: dict[str, np.ndarray],
    sig_by_c: dict[str, tuple[np.ndarray, np.ndarray]],
    n_donors: int,
    dev_seqs: dict[str, str] | None = None,
    need_ctx: bool = False,
) -> tuple[np.ndarray, np.ndarray | None]:
    """Count mutations falling at offset d in [-73, +73] around dyads per donor -> O_donor (n_donors, 147),
    and optionally C_donor (n_donors, 64) of 64-trinucleotide contexts of those in-window mutations.
    """
    O_don = np.zeros((n_donors, 147), dtype=np.float64)
    C_don = np.zeros((n_donors, 64), dtype=np.float64) if need_ctx else None
    lut = np.full(256, 4, dtype=np.uint8)
    for ch, v in ((b"A", 0), (b"C", 1), (b"G", 2), (b"T", 3)):
        lut[ch[0]] = v

    for c, dy in dyads_by_c.items():
        if dy.size == 0:
            continue
        pos_m, don_m = sig_by_c[c]
        if pos_m.size == 0:
            continue
        # Since dyads are spaced >= 200 bp (> 147 bp), each mutation can match AT MOST ONE dyad!
        idx = np.searchsorted(dy, pos_m)
        # Check nearest dyad left (idx-1) and right (idx)
        d_left = np.where(idx > 0, pos_m - dy[np.maximum(idx - 1, 0)], 10**9)
        d_right = np.where(idx < dy.size, pos_m - dy[np.minimum(idx, dy.size - 1)], -10**9)
        use_l = np.abs(d_left) <= 73
        use_r = (~use_l) & (np.abs(d_right) <= 73)
        hit = use_l | use_r
        if not np.any(hit):
            continue
        offs = np.where(use_l[hit], d_left[hit], d_right[hit]) + 73
        dons = don_m[hit]
        np.add.at(O_don, (dons, offs), 1.0)
        if need_ctx and dev_seqs is not None and C_don is not None:
            s = dev_seqs[c]
            p_hit = pos_m[hit]
            for d_i, p in zip(dons, p_hit):
                tri = s[int(p) - 1 : int(p) + 2]
                if len(tri) == 3:
                    b0, b1, b2 = lut[ord(tri[0])], lut[ord(tri[1])], lut[ord(tri[2])]
                    if b0 < 4 and b1 < 4 and b2 < 4:
                        C_don[int(d_i), int(b0 * 16 + b1 * 4 + b2)] += 1.0
    return O_don, C_don


def run_a2_overlay(
    label: str,
    dev_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    sig_data: dict,
    phi_flank_off_deg: float,
    phi_flank_all_deg: float,
    dyad_ww_info: tuple[np.ndarray, np.ndarray, complex, float, np.ndarray],
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 1201,
    is_gating: bool = True,
) -> tuple[dict, dict]:
    """Run G1.A(A2) context-normalized mutation rate overlay, 1,000 macro-block dyad-shift perms,
    and 1,000 donor-cluster bootstraps.
    """
    rng = np.random.default_rng([2026, 12, 3, seed])
    ww_mean, _, _, phi_dyad_deg, m_ctx = dyad_ww_info
    n_donors = len(sig_data["donors"])
    d_grid = np.arange(-73, 74, dtype=np.float64)
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))

    # Exact donor-stratified O_don (n_donors, 147) and E_don (n_donors, 147)
    O_don, C_don = _count_offsets_by_donor(dyads_by_c, sig_data["by_chrom"], n_donors, dev_seqs=dev_seqs, need_ctx=True)
    assert C_don is not None
    ctx_row_sums = np.maximum(m_ctx.sum(axis=1, keepdims=True).astype(np.float64), 1.0)
    P_ctx_d = m_ctx.astype(np.float64) / ctx_row_sums  # (64, 147), each row sums to 1
    E_don = C_don @ P_ctx_d  # (n_donors, 147), exact expected count per donor & offset!

    O_tot = O_don.sum(axis=0)
    E_tot = E_don.sum(axis=0)
    n_in_win_obs = int(O_tot.sum())
    r_obs = O_tot / np.maximum(E_tot, 1e-9)
    y_obs = r_obs - 1.0

    z_rate = s1_coeffs(y_obs[None, :], d_grid, ALL_FREQS, detrend=True)[0]
    s1_mut = np.abs(z_rate) ** 2
    p_star = float(1.0 / ON_FREQS[int(np.argmax(s1_mut[:N_ON]))])
    r_nb, d_nb = narrowband_metrics(s1_mut[:N_ON], s1_mut[N_ON:])
    obs_max_on = float(s1_mut[:N_ON].max())

    phi_rate_deg = wrap_deg(float(np.degrees(-np.angle(z_rate[f0_idx]))))
    phi_pred_off_deg = wrap_deg(phi_dyad_deg - phi_flank_off_deg)
    phi_pred_all_deg = wrap_deg(phi_dyad_deg - phi_flank_all_deg)
    phase_err_off_deg = wrap_deg(phi_rate_deg - phi_pred_off_deg)
    phase_err_all_deg = wrap_deg(phi_rate_deg - phi_pred_all_deg)
    a_rot_off = float(np.real(z_rate[f0_idx] * np.exp(1j * np.radians(phi_pred_off_deg))))
    a_rot_all = float(np.real(z_rate[f0_idx] * np.exp(1j * np.radians(phi_pred_all_deg))))

    # Run 1,000 macro-block dyad-shift permutations (delta in +/- [250, 500] bp) using flat expectation
    # O/(total/147) (see cp1_g1a_steer19_and_kmer_diag.py for 5-shift E_shift_exact flatness & masked-share verification)
    chrom_lens = {c: len(dev_seqs[c]) for c in dyads_by_c}
    mb_info = {}
    for c, dy in dyads_by_c.items():
        if is_vault_final("human", c):  # VERY FIRST GUARD (Steer 20i)
            continue
        if dy.size == 0:
            mb_info[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64), 0)
            continue
        mbs = dy // 10_000
        u_m, inv_m = np.unique(mbs, return_inverse=True)
        mb_info[c] = (dy, inv_m, int(u_m.size))

    # Build tapered DFT basis once for fast 1,000-shift evaluation
    from dsp_core import _basis, detrend_quad
    B_on = _basis(d_grid, ON_FREQS, nw=1.0)

    ge_perm = 0
    shift_mut_counts = np.empty(n_perm, dtype=np.int64)
    for pi in range(n_perm):
        sh_dyads = {}
        for c, (dy, inv_m, n_mb) in mb_info.items():
            if n_mb == 0:
                sh_dyads[c] = dy
                continue
            sgns = rng.choice([-1, 1], size=n_mb)
            sh = sgns * rng.integers(250, 501, size=n_mb)
            d_sh = np.clip(dy + sh[inv_m], 74, chrom_lens[c] - 75)
            d_sh.sort()
            sh_dyads[c] = d_sh
        O_sh_d, _ = _count_offsets_by_donor(sh_dyads, sig_data["by_chrom"], n_donors, need_ctx=False)
        O_sh = O_sh_d.sum(axis=0)
        tot_sh = int(O_sh.sum())
        shift_mut_counts[pi] = tot_sh
        if tot_sh > 0:
            y_sh = O_sh / (tot_sh / 147.0) - 1.0
            y_sh_dt = detrend_quad(y_sh[None, :], d_grid)
            s1_sh = np.abs((y_sh_dt @ B_on)[0]) ** 2
            if float(s1_sh.max()) >= obs_max_on:
                ge_perm += 1
    p_fwer_shift = float((ge_perm + 1) / (n_perm + 1))

    # 1,000 donor-cluster bootstraps for Delta_nb, A_rot, and phi_rate
    B_all = _basis(d_grid, ALL_FREQS, nw=1.0)
    active_d = np.flatnonzero(O_don.sum(axis=1) > 0)
    n_act = active_d.size
    b_dnb = np.empty(n_boot, dtype=np.float64)
    b_arot = np.empty(n_boot, dtype=np.float64)
    if n_act > 0:
        W_d = rng.multinomial(n_act, np.full(n_act, 1.0 / n_act), size=n_boot).astype(np.float64)
        bO = W_d @ O_don[active_d]  # (n_boot, 147)
        bE = W_d @ E_don[active_d]  # (n_boot, 147)
        bY = bO / np.maximum(bE, 1e-9) - 1.0
        bY_dt = detrend_quad(bY, d_grid)
        bZ = bY_dt @ B_all  # (n_boot, 63)
        bS1 = np.abs(bZ) ** 2
        b_dnb = bS1[:, :N_ON].max(axis=1) - np.abs(bS1[:, N_ON:]).max(axis=1)
        b_arot = np.real(bZ[:, f0_idx] * np.exp(1j * np.radians(phi_pred_off_deg)))
    else:
        b_dnb[:] = 0.0
        b_arot[:] = 0.0

    dnb_ci = [float(np.percentile(b_dnb, 2.5)), float(np.percentile(b_dnb, 97.5))]
    arot_ci = [float(np.percentile(b_arot, 2.5)), float(np.percentile(b_arot, 97.5))]

    # Per-donor summary for top donors (essential for descriptive SBS28!)
    per_donor = []
    if not is_gating:
        for di in active_d:
            o_i = O_don[di]
            e_i = E_don[di]
            if o_i.sum() < 50:
                continue
            yi = o_i / np.maximum(e_i, 1e-9) - 1.0
            zi = s1_coeffs(yi[None, :], d_grid, ALL_FREQS, detrend=True)[0]
            s1i = np.abs(zi) ** 2
            ri, _ = narrowband_metrics(s1i[:N_ON], s1i[N_ON:])
            ph_i = wrap_deg(float(np.degrees(-np.angle(zi[f0_idx]))))
            ar_i = float(np.real(zi[f0_idx] * np.exp(1j * np.radians(phi_pred_off_deg))))
            per_donor.append({
                "donor": sig_data["donors"][int(di)],
                "n_mut_in_window": int(o_i.sum()),
                "R_nb": round(float(ri), 3),
                "phi_rate_deg": round(ph_i, 2),
                "phase_err_vs_pred_deg": round(wrap_deg(ph_i - phi_pred_off_deg), 2),
                "A_rot": round(ar_i, 5),
            })
        per_donor.sort(key=lambda x: -x["n_mut_in_window"])

    crit_i = bool(p_fwer_shift <= 0.05)
    crit_ii = bool(r_nb >= 2.0 and dnb_ci[0] > 0.0)
    crit_iii = bool(abs(phase_err_off_deg) <= 30.0)
    crit_iv = bool(arot_ci[0] > 0.0)

    res = {
        "arm": label,
        "gating": is_gating,
        "n_donors_active_in_window": int(n_act),
        "n_mut_in_window_obs": n_in_win_obs,
        "shifted_in_window_mut_count_mean": round(float(shift_mut_counts.mean()), 1),
        "shifted_in_window_mut_count_p05_p95": [int(np.percentile(shift_mut_counts, 5)), int(np.percentile(shift_mut_counts, 95))],
        "obs_to_shift_mut_ratio": round(n_in_win_obs / max(float(shift_mut_counts.mean()), 1.0), 4),
        "P_star_bp": round(p_star, 4),
        "S1_mut_max_ON": round(obs_max_on, 6),
        "R_nb_S1_mut": round(float(r_nb), 3),
        "Delta_nb_S1_mut": round(float(d_nb), 6),
        "Delta_nb_donor_boot95_ci": [round(dnb_ci[0], 6), round(dnb_ci[1], 6)],
        "p_FWER_block_shift_1000": round(p_fwer_shift, 5),
        "phi_dyad_WW_deg": round(phi_dyad_deg, 2),
        "phi_pred_off_dyad_deg": round(phi_pred_off_deg, 2),
        "phi_pred_all_dev_deg": round(phi_pred_all_deg, 2),
        "phi_rate_deg": round(phi_rate_deg, 2),
        "phase_err_off_dyad_deg": round(phase_err_off_deg, 2),
        "phase_err_all_dev_deg": round(phase_err_all_deg, 2),
        "A_rot_off_dyad": round(a_rot_off, 6),
        "A_rot_donor_boot95_ci": [round(arot_ci[0], 6), round(arot_ci[1], 6)],
        "A_rot_all_dev": round(a_rot_all, 6),
        "criteria_numeric": {
            "i_block_shift_p_le_005": crit_i,
            "ii_Rnb_ge2_and_DeltaNb_lo95_gt0": crit_ii,
            "iii_phase_err_le_30deg": crit_iii,
            "iv_Arot_lo95_gt0": crit_iv,
            "all_numeric_i_to_iv_pass": bool(crit_i and crit_ii and crit_iii and crit_iv),
        },
    }
    if per_donor:
        res["per_donor_descriptive"] = per_donor

    plot_d = {
        "r_obs": r_obs,
        "s1_mut": s1_mut,
        "ww_dyad": ww_mean,
        "res": res,
    }
    return res, plot_d


def make_plot(pd_17_int: dict, pd_17_mn: dict, pd_28_int: dict, pd_17_meta: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(15.0, 8.6))
    d = np.arange(-73, 74, dtype=np.float64)
    t_ww = np.arange(-72.5, 73.0, 1.0)
    periods = 1.0 / ALL_FREQS
    ord_p = np.argsort(periods)
    p_s = periods[ord_p]

    # Panel A: SBS17b (GATING) r(d) on GSE296340 interphase chemical dyads vs dyad WW-SS
    ax = axes[0, 0]
    r17 = pd_17_int["res"]
    ax.plot(d, pd_17_int["r_obs"], color="#1f77b4", lw=1.4, label=f"SBS17b r(d)=O/E (n={r17['n_mut_in_window_obs']:,})")
    # Scale WW-SS to overlay cleanly around 1.0
    ww = pd_17_int["ww_dyad"] - pd_17_int["ww_dyad"].mean()
    ww_sc = 1.0 + 0.08 * (ww / max(np.max(np.abs(ww)), 1e-9))
    ax.plot(t_ww, ww_sc, color="#d62728", lw=1.1, ls="--", alpha=0.85, label=f"GSE296340 WW-SS (scaled, φ̂={r17['phi_dyad_WW_deg']}°)")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from HeLa S3 chemical dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A (GATING): SBS17b on GSE296340 Interphase Chemical\n"
        f"φ̂_rate={r17['phi_rate_deg']}°, φ̂_pred={r17['phi_pred_off_dyad_deg']}° (err={r17['phase_err_off_dyad_deg']}°), A_rot={r17['A_rot_off_dyad']:.4f}",
        fontsize=9.2,
    )
    ax.legend(fontsize=7.6, loc="upper right")

    # Panel B: S1^mut(f) narrowband spectra for SBS17b (broken across un-evaluated gaps per Steer 20g)
    ax = axes[0, 1]
    segs = [(p_s >= 7.5) & (p_s <= 9.01), (p_s >= 9.99) & (p_s <= 10.61), (p_s >= 11.49) & (p_s <= 13.51)]
    for pd_x, lbl, col in [
        (pd_17_int, "SBS17b Interphase Chem (PRIMARY)", "#1f77b4"),
        (pd_17_meta, "SBS17b Metaphase Chem (SENS)", "#2ca02c"),
        (pd_17_mn, "SBS17b GSE36979 MNase (DESC)", "#ff7f0e"),
    ]:
        sp = pd_x["s1_mut"][ord_p]
        rx = pd_x["res"]
        full_lbl = f"{lbl}: P*={rx['P_star_bp']:.2f}, R_nb={rx['R_nb_S1_mut']:.2f}, p={rx['p_FWER_block_shift_1000']:.4f}"
        for si, m in enumerate(segs):
            ax.plot(p_s[m], sp[m], color=col, lw=1.6, label=(full_lbl if si == 0 else None))
    ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14, label="ON [10.0, 10.6]")
    ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12, label="SB")
    ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
    ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
    ax.set_ylabel("S1^mut(f) = |Z_rate(f)|²")
    ax.set_title("G1.A: SBS17b Mutation-Rate Narrowband Spectra (DEV)", fontsize=9.5)
    ax.legend(fontsize=7.3, loc="upper right")

    # Panel C: SBS17b on GSE36979 descriptive MNase vs GSE296340 chemical overlay
    ax = axes[1, 0]
    r_mn = pd_17_mn["res"]
    ax.plot(d, pd_17_int["r_obs"], color="#1f77b4", lw=1.3, alpha=0.9, label=f"GSE296340 Chem Interphase (n={r17['n_mut_in_window_obs']:,})")
    ax.plot(d, pd_17_mn["r_obs"], color="#ff7f0e", lw=1.3, alpha=0.85, label=f"GSE36979 MNase DESC (n={r_mn['n_mut_in_window_obs']:,})")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A Reference Overlay: Chemical vs. Descriptive MNase\n"
        f"MNase: P*={r_mn['P_star_bp']:.2f}, R_nb={r_mn['R_nb_S1_mut']:.2f}, err={r_mn['phase_err_off_dyad_deg']}°",
        fontsize=9.2,
    )
    ax.legend(fontsize=7.6, loc="upper right")

    # Panel D: SBS28 (DESCRIPTIVE PER-DONOR) r(d) on GSE296340 interphase chemical
    ax = axes[1, 1]
    r28 = pd_28_int["res"]
    ax.plot(d, pd_28_int["r_obs"], color="#9467bd", lw=1.4, label=f"SBS28 pooled DESC (n={r28['n_mut_in_window_obs']:,}, N_eff=1.40)")
    ax.plot(t_ww, ww_sc, color="#d62728", lw=1.0, ls="--", alpha=0.8, label="GSE296340 WW-SS (scaled)")
    ax.axhline(1.0, color="k", lw=0.6, ls=":")
    ax.axvline(0, color="k", lw=0.6, ls=":")
    ax.set_xlim(-73, 73)
    ax.set_xlabel("Signed offset from HeLa S3 chemical dyad d (bp)")
    ax.set_ylabel("Context-normalized mutation rate r(d)")
    ax.set_title(
        f"G1.A (DESCRIPTIVE, 6 donors, 0 SBS17b-neg): SBS28\n"
        f"R_nb={r28['R_nb_S1_mut']:.2f}, p_shift={r28['p_FWER_block_shift_1000']:.4f}, err={r28['phase_err_off_dyad_deg']}°",
        fontsize=9.2,
    )
    ax.legend(fontsize=7.6, loc="upper right")

    fig.tight_layout(h_pad=2.2, w_pad=1.8)
    out = RES_DIR / "fig_cp1_g1a_claimA_overlay.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    print("1. Loading hg38 DEV autosomes, staged somatic mutations, and staged human dyads...", flush=True)
    hg_seqs, _ = load_fasta_with_lens(DATA_DIR / "shared" / "hg38.fa.gz", "human", set(DEV_SETS["human"]))
    som = load_somatic_dev(STAGED_DIR / "human_dev_somatic.tsv.gz")
    dy_int = load_staged_tsv(STAGED_DIR / "human_gse296340_interphase_dev_dyads.tsv.gz", "human")
    dy_meta = load_staged_tsv(STAGED_DIR / "human_gse296340_metaphase_dev_dyads.tsv.gz", "human")
    dy_sh = load_staged_tsv(STAGED_DIR / "human_gse296340_shared_dev_dyads.tsv.gz", "human")
    dy_mn = load_staged_tsv(STAGED_DIR / "human_gse36979_mnase_dev_dyads.tsv.gz", "human")

    print("2. Computing dyad WW-SS phases and exact 64-trinucleotide expected matrices...", flush=True)
    info_int = compute_dyad_ww_and_ctx64(hg_seqs, dy_int)
    info_meta = compute_dyad_ww_and_ctx64(hg_seqs, dy_meta)
    info_sh = compute_dyad_ww_and_ctx64(hg_seqs, dy_sh)
    info_mn = compute_dyad_ww_and_ctx64(hg_seqs, dy_mn)
    print(f"   Dyad WW-SS phi(f0): interphase={info_int[3]}°, metaphase={info_meta[3]}°, shared={info_sh[3]}°, MNase={info_mn[3]}°", flush=True)

    print("3. Running A1 fresh mutation-anchored WW-SS periodicity (off-dyad >73bp & full-DEV)...", flush=True)
    a1_17 = run_a1_flank_periodicity(hg_seqs, som["SBS17b"], dy_int, n_perm=1000, seed=1101)
    a1_28 = run_a1_flank_periodicity(hg_seqs, som["SBS28"], dy_int, n_perm=1000, seed=1102)
    print("   A1 SBS17b:", json.dumps(a1_17, indent=2), flush=True)
    print("   A1 SBS28:", json.dumps(a1_28, indent=2), flush=True)

    print("4. Running A2 chemical & descriptive MNase overlays (1,000 block-shifts + 1,000 donor boots)...", flush=True)
    r17_int, pd17_int = run_a2_overlay("SBS17b_GSE296340_interphase_PRIMARY", hg_seqs, dy_int, som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_int, seed=1201, is_gating=True)
    r17_meta, pd17_meta = run_a2_overlay("SBS17b_GSE296340_metaphase_SENS", hg_seqs, dy_meta, som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_meta, seed=1202, is_gating=False)
    r17_sh, _ = run_a2_overlay("SBS17b_GSE296340_shared_pm2bp_SENS", hg_seqs, dy_sh, som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_sh, seed=1203, is_gating=False)
    r17_mn, pd17_mn = run_a2_overlay("SBS17b_GSE36979_mnase_DESC", hg_seqs, dy_mn, som["SBS17b"], a1_17["phi_mut_flank_WW_off_dyad_deg"], a1_17["phi_mut_flank_WW_all_dev_deg"], info_mn, seed=1204, is_gating=False)
    r28_int, pd28_int = run_a2_overlay("SBS28_GSE296340_interphase_DESC", hg_seqs, dy_int, som["SBS28"], a1_28["phi_mut_flank_WW_off_dyad_deg"], a1_28["phi_mut_flank_WW_all_dev_deg"], info_int, seed=1205, is_gating=False)

    make_plot(pd17_int, pd17_mn, pd28_int, pd17_meta)

    out = {
        "gate": "G1.A_claimA_steer9_closure",
        "A1_sequence_only": {"SBS17b": a1_17, "SBS28": a1_28},
        "A2_overlays": {
            "SBS17b_GSE296340_interphase_GATING": r17_int,
            "SBS17b_GSE296340_metaphase_sensitivity": r17_meta,
            "SBS17b_GSE296340_shared_pm2bp_sensitivity": r17_sh,
            "SBS17b_GSE36979_mnase_descriptive": r17_mn,
            "SBS28_GSE296340_interphase_descriptive": r28_int,
        },
        "G1A_numeric_gating_passed_pending_OJR_S1_plot": bool(r17_int["criteria_numeric"]["all_numeric_i_to_iv_pass"]),
    }
    (RES_DIR / "cp1_g1a_claimA.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2), flush=True)


if __name__ == "__main__":
    main()
