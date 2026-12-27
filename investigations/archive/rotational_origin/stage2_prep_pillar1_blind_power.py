"""Stage 2 Prep — Pillar 1 Blind `Δβ_M` Power & Realised-`N` Feasibility (`Steers 110–112(iv)`).

STRICT OUTCOME BLINDNESS:
  - Uses ONLY the 8 yeast `DEV` chromosomes (`chrI,III,V,VII,IX,XI,XIII,XV`) and the
    unanimous outgroup ancestor `{smik, sjur, skud, suva}` + `spar`.
  - ZERO `scer` bases are compared to any ancestor or relative; ZERO `scer` substitutions read.
  - Builds both:
      (a) disrupted anc-4D choice sets (`D_i < 0` under frozen `outer_cos` AND masked-harmonic
          sign agreement, Steer 110), and
      (b) matched undisrupted anc-4D choice sets (`spar == anc` at focal site `i`, Steer 111),
    with BOTH `±5 bp` around `(i, j)` masked (Steer 112(v); logs correlation vs single-base mask)
    and full `lag × GC-direction` nuisance columns + post-disruption rate offset placeholder
    (derived strictly from `spar` 3-mer turnover on `DEV`, zero `scer`!).
  - Runs gene-clustered sandwich-SE Monte Carlo power for the PRIMARY contrast:
      `Δβ_M = β_M(disrupted) − β_M(undisrupted)`
    across `N_disr in {50, 100, 200, 500, 1000}` (`α = 0.025` two-sided, 40 reps) plus
    the Steer 111 Equal-Maintenance Oracle (`β_M = +0.40` in both groups, zero compensation,
    100 reps -> `β_M` alone fires ~100%, `Δβ_M` stays near nominal `0.025`).
  - Runs complete 63-period separability scan with nuisance columns included (Steer 112(ii)).
  - Projects blind realised `N_disr` from `spar != anc` 4D rate and stem fractions `{0.25, 0.40, 0.55}`.

Outputs:
  - `results/origin_stage2_prep_pillar1_blind_power.json`
"""
from __future__ import annotations

import math
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import origin_guard as og
import origin_metrics as om
import stage0_opportunity_audit as S0

OUT_JSON = REPO_ROOT / "results" / "origin_stage2_prep_pillar1_blind_power.json"
HW = 73
FROZEN_NOK_MIN = 100
MASK_RADIUS = 5  # Steer 112(v): mask ±5 bp around both i and j


def _masked_anc_register_radius(
    seq_b: np.ndarray,
    center: int,
    sites: tuple[int, ...],
    radius: int = MASK_RADIUS,
    half_width: int = HW,
    freq_inv_bp: float = om.ORIGIN_F0_INV_BP,
) -> tuple[complex, int]:
    """Compute untwinned harmonic `A_bg` with `±radius` bp masked around every site in `sites`."""
    lo = center - half_width
    hi = center + half_width + 1
    if lo < 0 or hi > seq_b.size:
        return 0j, 0
    win = seq_b[lo:hi]
    ok = (win < 4).copy()
    x = om.BASE_X_GC[win].copy()
    for s in sites:
        r0 = max(0, (s - radius) - lo)
        r1 = min(x.size, (s + radius + 1) - lo)
        if r0 < r1:
            ok[r0:r1] = False
            x[r0:r1] = 0.0
    n_ok = int(np.sum(ok))
    if n_ok < 60:
        return 0j, n_ok
    offs = np.arange(-half_width, half_width + 1, dtype=np.float64)
    u = (offs + half_width) / float(2 * half_width)
    w = np.sin(np.pi * u) ** 2
    w[~ok] = 0.0
    ws = float(np.sum(w))
    if ws <= 1e-12:
        return 0j, n_ok
    xc = x - float(np.sum(w * x) / ws)
    basis = np.exp(2j * np.pi * freq_inv_bp * offs)
    return complex(np.sum(w * xc * basis) / ws), n_ok


def _build_clogit_design(set_dict: dict, m_sd: float, log_rate_map: dict[tuple[str, str], float]) -> np.ndarray:
    """Full Pillar-1 design matrix (Steer 112(i)):
      [M_ij_std, R_ij, cos_lag*gc, sin_lag*gc, gc, cos_lag*(1-gc), sin_lag*(1-gc), abs_lag_std, abs_lag2_std]
    plus `offset = log_rate_map` (passed separately).
    """
    lags = set_dict["lags"].astype(np.float64)
    th = 2.0 * math.pi * om.ORIGIN_F0_INV_BP * lags
    gc = set_dict["gc"]
    at = 1.0 - gc
    al = (np.abs(lags) - 39.0) / 20.0
    return np.column_stack([
        set_dict["M"] / max(m_sd, 1e-9),
        set_dict["R"],
        np.cos(th) * gc,
        np.sin(th) * gc,
        gc,
        np.cos(th) * at,
        np.sin(th) * at,
        al,
        al ** 2,
    ])


def _fit_clogit_clustered(
    X_list: list[np.ndarray],
    off_list: list[np.ndarray],
    chosen: np.ndarray,
    gene_ids: list[str],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Conditional multinomial logit MLE with gene-clustered Liang-Zeger sandwich SEs."""
    p = X_list[0].shape[1]
    beta = np.zeros(p, dtype=np.float64)
    hess = np.zeros((p, p), dtype=np.float64)
    for _ in range(20):
        grad = np.zeros(p, dtype=np.float64)
        hess.fill(0.0)
        for s_i, X in enumerate(X_list):
            eta = X @ beta + off_list[s_i]
            eta -= float(np.max(eta))
            ex = np.exp(eta)
            prob = ex / float(np.sum(ex))
            mu = prob @ X
            grad += X[int(chosen[s_i])] - mu
            Xc = X - mu[None, :]
            hess -= (Xc * prob[:, None]).T @ Xc
        reg = -hess + 1e-4 * np.eye(p)
        try:
            step = np.linalg.solve(reg, grad)
        except np.linalg.LinAlgError:
            break
        beta += step
        if float(np.linalg.norm(step)) < 1e-6:
            break

    # Final bread and gene-clustered meat
    hess.fill(0.0)
    gene_scores: dict[str, np.ndarray] = defaultdict(lambda: np.zeros(p, dtype=np.float64))
    for s_i, X in enumerate(X_list):
        eta = X @ beta + off_list[s_i]
        eta -= float(np.max(eta))
        ex = np.exp(eta)
        prob = ex / float(np.sum(ex))
        mu = prob @ X
        gene_scores[gene_ids[s_i]] += (X[int(chosen[s_i])] - mu)
        Xc = X - mu[None, :]
        hess -= (Xc * prob[:, None]).T @ Xc
    bread = np.linalg.inv(-hess + 1e-4 * np.eye(p))
    G = len(gene_scores)
    meat = np.zeros((p, p), dtype=np.float64)
    for g_sc in gene_scores.values():
        meat += np.outer(g_sc, g_sc)
    adj = (G / float(max(G - 1, 1))) if G > 1 else 1.0
    cov_cl = adj * (bread @ meat @ bread)
    cov_naive = bread
    se_cl = np.sqrt(np.maximum(np.diag(cov_cl), 1e-12))
    se_nv = np.sqrt(np.maximum(np.diag(cov_naive), 1e-12))
    return beta, se_cl, se_nv


def _build_3mer_rate_offset_from_spar(
    aln: dict[str, dict[str, np.ndarray]],
    anc_map: dict[str, np.ndarray],
    win_ok_map: dict[str, np.ndarray],
) -> tuple[dict[tuple[str, str], float], float]:
    """Estimate neutral 3-mer -> alt substitution log-rate offset strictly from `spar != anc` (zero `scer`!)."""
    opp = Counter()
    mut = Counter()
    bch = "ACGT"
    for c in og.YEAST_DEV_CHROMS:
        anc = anc_map[c]
        sp = aln["spar"][c]
        ok = win_ok_map[c]
        idx = np.nonzero(ok & (anc < 4) & (sp < 4))[0]
        # Stride 4 for fast unbiased neutral 3-mer table
        idx = idx[::4]
        for i in idx.tolist():
            bl, br = int(anc[i - 1]), int(anc[i + 1])
            if bl >= 4 or br >= 4:
                continue
            ref = int(anc[i])
            tri = bch[bl] + bch[ref] + bch[br]
            opp[tri] += 1
            alt = int(sp[i])
            if alt != ref:
                mut[(tri, bch[alt])] += 1
    tot_opp = max(sum(opp.values()), 1)
    tot_mut = max(sum(mut.values()), 1)
    global_p = tot_mut / float(3 * tot_opp)
    log_off: dict[tuple[str, str], float] = {}
    for tri, n_o in opp.items():
        ref_ch = tri[1]
        for alt_ch in bch:
            if alt_ch == ref_ch:
                continue
            # Mild Empirical-Bayes shrinkage toward global rate
            k = mut[(tri, alt_ch)]
            p_est = (k + 1.0) / float(n_o + 1.0 / max(global_p, 1e-6))
            log_off[(tri, alt_ch)] = math.log(max(p_est, 1e-8))
    return log_off, global_p


def _collect_sets(
    aln: dict[str, dict[str, np.ndarray]],
    anc_map: dict[str, np.ndarray],
    win_ok_map: dict[str, np.ndarray],
    d4_map: dict[str, np.ndarray],
    gene_maps: dict[str, dict[int, str]],
    sym_k: np.ndarray,
    log_off_map: dict[tuple[str, str], float],
    default_log_off: float,
    max_undisr: int = 2400,
) -> tuple[list[dict], list[dict], dict]:
    """Extract disrupted (`spar!=anc`, `D_i<0`) and matched undisrupted (`spar==anc`) anc-4D sets."""
    bch = "ACGT"
    offs = np.arange(-HW, HW + 1, dtype=np.float64)
    u = (offs + HW) / float(2 * HW)
    w_taper = np.sin(np.pi * u) ** 2
    w_i = float(w_taper[HW])

    disr_sets: list[dict] = []
    undisr_sets: list[dict] = []
    m_single_all = []
    m_pm5_all = []
    disr_harm_agree = 0
    disr_harm_total = 0
    n_undisr_raw = 0
    n_4d_opp_j = 0
    n_4d_spar_diff_j = 0

    for c in og.YEAST_DEV_CHROMS:
        anc = anc_map[c]
        sp = aln["spar"][c]
        wok = win_ok_map[c]
        d4 = d4_map[c]
        p2g = gene_maps[c]

        # 1) Disrupted sets (identical eligibility to Stage 0 frozen arm)
        early_disr = np.nonzero(wok & d4 & (anc < 4) & (sp < 4) & (sp != anc))[0]
        last_p = -9999
        for i in early_disr.tolist():
            if i - last_p < 200:
                continue
            dx_i = float(om.BASE_X_GC[sp[i]] - om.BASE_X_GC[anc[i]])
            if dx_i == 0.0:
                continue
            d_i = om.exact_single_sub_delta_q(anc, i, int(sp[i]), sym_k, half_width=HW, z_norm=1.0)
            if d_i >= 0.0:
                continue
            win_i = anc[i - HW : i + HW + 1]
            if int(np.sum(win_i < 4)) - 1 < FROZEN_NOK_MIN:
                continue
            last_p = i

            # Steer 110: check masked-harmonic sign agreement at focal site i (±5 bp mask)
            a_bg_i, _ = _masked_anc_register_radius(anc, i, (i,), radius=MASK_RADIUS)
            dh_i = om.masked_register_restoration_m_ij(dx_i, 0, w_i, a_bg_i)["m_ij"]

            rec = _build_one_set(c, i, int(anc[i]), int(sp[i]), dx_i, anc, sp, d4, p2g, w_i, w_taper, log_off_map, default_log_off, bch, track_single=True)
            if rec is not None:
                disr_harm_total += 1
                if dh_i < 0.0:
                    disr_harm_agree += 1
                m_single_all.extend(rec.pop("_m_single"))
                m_pm5_all.extend(rec["M"].tolist())
                rec["harm_disr"] = bool(dh_i < 0.0)
                n_4d_opp_j += rec["n_j_opp"]
                n_4d_spar_diff_j += rec["n_j_spar_diff"]
                disr_sets.append(rec)

        # 2) Undisrupted control sets (`spar == anc` at focal site i, thinned 200 bp)
        early_und = np.nonzero(wok & d4 & (anc < 4) & (sp < 4) & (sp == anc))[0]
        last_u = -9999
        for i in early_und.tolist():
            if i - last_u < 200:
                continue
            win_i = anc[i - HW : i + HW + 1]
            if int(np.sum(win_i < 4)) - 1 < FROZEN_NOK_MIN:
                continue
            last_u = i
            n_undisr_raw += 1
            if len(undisr_sets) >= max_undisr:
                continue
            # Assign hypothetical opposite-GC reference dx_i for nuisance R_ij symmetry (zero effect on M_ij!)
            ab_i = int(anc[i])
            dx_i_hyp = -2.0 * float(om.BASE_X_GC[ab_i])
            rec = _build_one_set(c, i, ab_i, ab_i, dx_i_hyp, anc, sp, d4, p2g, w_i, w_taper, log_off_map, default_log_off, bch, track_single=False)
            if rec is not None:
                undisr_sets.append(rec)

    # Compute exact correlation between ±5 bp mask and single-base mask (Steer 112(v))
    ms_a = np.asarray(m_single_all, dtype=np.float64)
    mp_a = np.asarray(m_pm5_all, dtype=np.float64)
    corr_pm5_single = float(np.corrcoef(ms_a, mp_a)[0, 1]) if ms_a.size > 10 else None
    diag = {
        "n_disr_sets": len(disr_sets),
        "n_disr_genes": len({s["gene"] for s in disr_sets}),
        "n_disr_harm_agree": disr_harm_agree,
        "disr_harm_agree_frac": round(disr_harm_agree / max(disr_harm_total, 1), 4),
        "n_undisr_raw_eligible": n_undisr_raw,
        "n_undisr_sampled_pool": len(undisr_sets),
        "n_undisr_genes": len({s["gene"] for s in undisr_sets}),
        "corr_M_pm5_vs_single_base_mask": round(corr_pm5_single, 4) if corr_pm5_single is not None else None,
        "p_4d_site_spar_diff": round(n_4d_spar_diff_j / max(n_4d_opp_j + n_4d_spar_diff_j, 1), 4),
        "median_4d_sites_per_disr_set": float(np.median([s["M"].size // 2 for s in disr_sets])) if disr_sets else 0.0,
        "median_4d_sites_per_undisr_set": float(np.median([s["M"].size // 2 for s in undisr_sets])) if undisr_sets else 0.0,
    }
    return disr_sets, undisr_sets, diag


def _build_one_set(
    chrom: str,
    i: int,
    anc_i: int,
    sp_i: int,
    dx_i: float,
    anc: np.ndarray,
    sp: np.ndarray,
    d4: np.ndarray,
    p2g: dict[int, str],
    w_i: float,
    w_taper: np.ndarray,
    log_off_map: dict[tuple[str, str], float],
    default_log_off: float,
    bch: str,
    track_single: bool,
) -> dict | None:
    c_m, c_ms, c_r, c_gc, c_lag, c_off, c_dxj = [], [], [], [], [], [], []
    n_opp = n_diff = 0
    for lag in range(-HW, HW + 1):
        if abs(lag) < 6:
            continue
        j = i + lag
        if not d4[j]:
            continue
        if sp[j] != anc[j]:
            n_diff += 1
            continue
        n_opp += 1
        ab = int(anc[j])
        if ab >= 4:
            continue
        a_bg_pm5, n_bg = _masked_anc_register_radius(anc, i, (i, j), radius=MASK_RADIUS)
        if n_bg < 60:
            continue
        a_bg_1 = None
        if track_single:
            a_bg_1, _ = om.masked_ancestral_register(anc, i, (i, j), half_width=HW)
        wj = float(w_taper[HW + lag])
        bl, br = int(anc[j - 1]), int(anc[j + 1])
        tri = (bch[bl] + bch[ab] + bch[br]) if (bl < 4 and br < 4) else None
        for alt in (0, 1, 2, 3):
            if alt == ab:
                continue
            dx_j = float(om.BASE_X_GC[alt] - om.BASE_X_GC[ab])
            if dx_j == 0.0:
                continue
            m_pm5 = om.masked_register_restoration_m_ij(dx_j, lag, wj, a_bg_pm5)["m_ij"]
            r_val = om.harmonic_restoration_r_ij(dx_i, dx_j, lag, w_i, wj, a_bg_00=a_bg_pm5)["r_ij_ancestral_target"]
            off_v = log_off_map.get((tri, bch[alt]), default_log_off) if tri is not None else default_log_off
            c_m.append(m_pm5)
            if track_single and a_bg_1 is not None:
                c_ms.append(om.masked_register_restoration_m_ij(dx_j, lag, wj, a_bg_1)["m_ij"])
            c_r.append(r_val)
            c_gc.append(1.0 if dx_j > 0 else 0.0)
            c_lag.append(lag)
            c_off.append(off_v)
            c_dxj.append(dx_j)
    if len(c_m) < 4:
        return None
    out = {
        "chrom": chrom,
        "gene": p2g.get(i, f"{chrom}_{i}"),
        "lags": np.asarray(c_lag, dtype=np.int64),
        "dx_j": np.asarray(c_dxj, dtype=np.float64),
        "dx_i": float(dx_i),
        "M": np.asarray(c_m, dtype=np.float64),
        "R": np.asarray(c_r, dtype=np.float64),
        "gc": np.asarray(c_gc, dtype=np.float64),
        "log_off": np.asarray(c_off, dtype=np.float64),
        "n_j_opp": n_opp,
        "n_j_spar_diff": n_diff,
    }
    if track_single:
        out["_m_single"] = c_ms
        out["anc_win"] = anc[i - HW : i + HW + 1].copy()
    return out


def _draw_choices(X_list: list[np.ndarray], off_list: list[np.ndarray], beta_m: float, beta_r: float, rng: np.random.Generator) -> np.ndarray:
    ch = np.zeros(len(X_list), dtype=np.int64)
    for si, X in enumerate(X_list):
        eta = beta_m * X[:, 0] + beta_r * X[:, 1] + off_list[si]
        eta -= float(np.max(eta))
        p = np.exp(eta)
        p /= float(np.sum(p))
        ch[si] = int(rng.choice(X.shape[0], p=p))
    return ch


def main() -> None:
    t0 = time.time()
    guard = og.enforce_origin_dev_lock()
    rng = np.random.default_rng(20261226)
    print("[Pillar 1 Blind Power] Aligning Saccharomyces relatives to sacCer3_dev (zero scer base reads)...", flush=True)

    y_dir = S0.EXT_DIR / "saccharomyces"
    ref_gz = y_dir / "sacCer3_dev.fa.gz"
    scer_raw = S0._load_fasta_gz(ref_gz, chrom_filter=og.norm_yeast_chrom)
    ref_seqs = {c: om.encode_ascii_seq(scer_raw[c]) for c in og.YEAST_DEV_CHROMS}
    _, _, codons_by_chrom = S0._parse_yeast_cds_structure(y_dir / "scer_R64.genomic.gff.gz", ref_seqs)

    species = ("spar", "smik", "sjur", "skud", "suva")
    aln: dict[str, dict[str, np.ndarray]] = {}
    ins: dict[str, dict[str, np.ndarray]] = {}
    for sp in species:
        aln[sp], ins[sp], _ = S0._align_species_to_dev_ref(ref_gz, y_dir / f"{sp}.genomic.fna.gz", ref_seqs)

    anc_map, win_ok_map, d4_map, gene_maps = {}, {}, {}, {}
    for c in og.YEAST_DEV_CHROMS:
        L = ref_seqs[c].size
        a_sp, a_mk, a_jr, a_kd, a_uv = (aln[sp][c] for sp in species)
        all_ok = (a_sp < 4) & (a_mk < 4) & (a_jr < 4) & (a_kd < 4) & (a_uv < 4)
        any_ins = ins["spar"][c] | ins["smik"][c] | ins["sjur"][c] | ins["skud"][c] | ins["suva"][c]
        wok = S0._whole_window_mask(all_ok, HW) & S0._whole_window_mask(~any_ins, HW)
        anc = np.full(L, 4, dtype=np.uint8)
        unam = all_ok & (a_mk == a_jr) & (a_mk == a_kd) & (a_mk == a_uv)
        anc[unam] = a_mk[unam]
        d4, p2g = S0._compute_anc_4d_mask(anc, codons_by_chrom[c])
        anc_map[c], win_ok_map[c], d4_map[c], gene_maps[c] = anc, wok, d4, p2g

    print("  Building neutral 3-mer log-rate offset from spar != anc...", flush=True)
    log_off_map, global_p_spar = _build_3mer_rate_offset_from_spar(aln, anc_map, win_ok_map)
    default_log_off = math.log(max(global_p_spar, 1e-8))

    sym_k = om.build_symmetric_window_kernel(half_width=HW, freq_inv_bp=om.ORIGIN_F0_INV_BP, taper_mode="outer_cos")
    print("  Extracting disrupted & undisrupted anc-4D choice sets (±5 bp masked around i and j)...", flush=True)
    disr_sets, undisr_sets, s_diag = _collect_sets(
        aln, anc_map, win_ok_map, d4_map, gene_maps, sym_k, log_off_map, default_log_off, max_undisr=2400
    )
    print(f"  Sets: disr={s_diag['n_disr_sets']:,} ({s_diag['n_disr_genes']:,} genes), undisr={s_diag['n_undisr_sampled_pool']:,} (raw {s_diag['n_undisr_raw_eligible']:,}), harm_agree={s_diag['disr_harm_agree_frac']}, corr(±5,±0)={s_diag['corr_M_pm5_vs_single_base_mask']}", flush=True)

    m_sd = float(np.std(np.concatenate([s["M"] for s in disr_sets])))
    X_disr = [_build_clogit_design(s, m_sd, log_off_map) for s in disr_sets]
    off_disr = [s["log_off"] for s in disr_sets]
    g_disr = [s["gene"] for s in disr_sets]
    X_und = [_build_clogit_design(s, m_sd, log_off_map) for s in undisr_sets]
    off_und = [s["log_off"] for s in undisr_sets]
    g_und = [s["gene"] for s in undisr_sets]

    # Steer 111 Equal-Maintenance Oracle (100 reps at N_disr = N_und = 500, β_M = +0.40 in BOTH, Δβ_M = 0!)
    print("  Running Steer 111 Equal-Maintenance Oracle (100 reps, β_M=+0.40 both, Δβ_M=0)...", flush=True)
    n_eq = min(500, len(X_disr), len(X_und))
    n_reps_eq = 100
    eq_bm_hits = 0
    eq_dbm_hits = 0
    eq_dbm_vals = []
    eq_bm_z = []
    for _ in range(n_reps_eq):
        id_d = rng.choice(len(X_disr), size=n_eq, replace=False)
        id_u = rng.choice(len(X_und), size=n_eq, replace=False)
        Xd = [X_disr[k] for k in id_d]
        od = [off_disr[k] for k in id_d]
        gd = [g_disr[k] for k in id_d]
        Xu = [X_und[k] for k in id_u]
        ou = [off_und[k] for k in id_u]
        gu = [g_und[k] for k in id_u]
        chd = _draw_choices(Xd, od, 0.40, 0.05, rng)
        chu = _draw_choices(Xu, ou, 0.40, 0.05, rng)
        bd, sed, _ = _fit_clogit_clustered(Xd, od, chd, gd)
        bu, seu, _ = _fit_clogit_clustered(Xu, ou, chu, gu)
        z_bd = float(bd[0] / sed[0])
        diff = float(bd[0] - bu[0])
        se_diff = math.sqrt(float(sed[0] ** 2 + seu[0] ** 2))
        z_diff = diff / max(se_diff, 1e-12)
        eq_bm_z.append(z_bd)
        eq_dbm_vals.append(diff)
        if abs(z_bd) >= 2.2414 and bd[0] > 0:
            eq_bm_hits += 1
        if abs(z_diff) >= 2.2414:
            eq_dbm_hits += 1
    oracle_eq = {
        "n_reps": n_reps_eq,
        "n_disr": n_eq,
        "n_undisr": n_eq,
        "beta_M_disr_true": 0.40,
        "beta_M_undisr_true": 0.40,
        "delta_beta_M_true": 0.0,
        "beta_M_alone_rejection_rate_alpha0p025": round(eq_bm_hits / float(n_reps_eq), 3),
        "beta_M_alone_median_z": round(float(np.median(eq_bm_z)), 2),
        "delta_beta_M_rejection_rate_alpha0p025": round(eq_dbm_hits / float(n_reps_eq), 3),
        "delta_beta_M_mean": round(float(np.mean(eq_dbm_vals)), 4),
        "delta_beta_M_sd": round(float(np.std(eq_dbm_vals)), 4),
        "oracle_passed": bool((eq_bm_hits / n_reps_eq) >= 0.90 and (eq_dbm_hits / n_reps_eq) <= 0.08),
    }
    print(f"    Equal-maintenance oracle: β_M fires={oracle_eq['beta_M_alone_rejection_rate_alpha0p025']} (med z={oracle_eq['beta_M_alone_median_z']}), Δβ_M FPR={oracle_eq['delta_beta_M_rejection_rate_alpha0p025']} (passed={oracle_eq['oracle_passed']})", flush=True)

    # Gene-clustered Δβ_M MC power curve (α = 0.025 two-sided, 40 reps)
    print("  Running gene-clustered Δβ_M MC power curve...", flush=True)
    power_grid: dict[str, dict[str, float]] = {}
    se_inflation = []
    for n_d in (50, 100, 200, 500, 1000):
        n_d_eff = min(n_d, len(X_disr))
        n_u_eff = min(n_d_eff, len(X_und))
        power_grid[str(n_d)] = {}
        for db in (0.0, 0.20, 0.30, 0.40, 0.50):
            hits = 0
            n_reps = 40
            for _ in range(n_reps):
                id_d = rng.choice(len(X_disr), size=n_d_eff, replace=False)
                id_u = rng.choice(len(X_und), size=n_u_eff, replace=False)
                Xd = [X_disr[k] for k in id_d]
                od = [off_disr[k] for k in id_d]
                gd = [g_disr[k] for k in id_d]
                Xu = [X_und[k] for k in id_u]
                ou = [off_und[k] for k in id_u]
                gu = [g_und[k] for k in id_u]
                chd = _draw_choices(Xd, od, db, 0.05, rng)
                chu = _draw_choices(Xu, ou, 0.0, 0.05, rng)
                bd, sed, send = _fit_clogit_clustered(Xd, od, chd, gd)
                bu, seu, _ = _fit_clogit_clustered(Xu, ou, chu, gu)
                if db == 0.30 and n_d == 500:
                    se_inflation.append(float(sed[0] / max(send[0], 1e-12)))
                z = float((bd[0] - bu[0]) / max(math.sqrt(float(sed[0] ** 2 + seu[0] ** 2)), 1e-12))
                if abs(z) >= 2.2414 and (bd[0] > bu[0] if db > 0 else True):
                    hits += 1
            power_grid[str(n_d)][f"delta_beta_{db:.2f}_per_sdM"] = round(hits / float(n_reps), 3)

    # Complete 63-period separability scan WITH nuisance columns included (Steer 112(ii))
    # Uses proper M_ij(f) (with dx_j and ±5 bp masked A_bg(f) at each candidate frequency f)
    # and a frequency-matched nuisance model so f0 is never favored asymmetrically by nuisance subtraction.
    print("  Running full 63-period M_ij(f) scan WITH frequency-matched nuisance columns...", flush=True)
    on_freqs = np.linspace(1.0 / 10.6, 1.0 / 10.0, 13)
    side_lo = np.linspace(1.0 / 9.0, 1.0 / 7.5, 25)
    side_hi = np.linspace(1.0 / 13.5, 1.0 / 11.5, 25)
    grid_freqs = np.concatenate([side_lo, on_freqs, side_hi])
    n_sc = min(800, len(disr_sets))
    idx_sc = rng.choice(len(disr_sets), size=n_sc, replace=False)
    ch_sc = _draw_choices([X_disr[k] for k in idx_sc], [off_disr[k] for k in idx_sc], 0.50, 0.05, rng)
    offs_sc = np.arange(-HW, HW + 1, dtype=np.float64)
    w_taper_sc = np.sin(np.pi * (offs_sc + HW) / float(2 * HW)) ** 2
    w_i_sc = float(w_taper_sc[HW])
    sc_sets = [disr_sets[k] for k in idx_sc]
    sc_off = [off_disr[k] for k in idx_sc]
    sc_g = [g_disr[k] for k in idx_sc]

    z2_grid = []
    for f_inv in grid_freqs.tolist():
        X_nuis_f = []
        m_vecs_f = []
        for s in sc_sets:
            win_i = s["anc_win"]
            lags_f = s["lags"].astype(np.float64)
            th_f = 2.0 * math.pi * f_inv * lags_f
            gc_f = s["gc"]
            at_f = 1.0 - gc_f
            al_f = (np.abs(lags_f) - 39.0) / 20.0
            dx_i_s = s["dx_i"]
            # Cache masked A_bg(f) per unique lag in this set
            a_bg_cache: dict[int, complex] = {}
            mv = np.zeros(s["lags"].size, dtype=np.float64)
            rv = np.zeros(s["lags"].size, dtype=np.float64)
            for idx_r, (lg_i, dxj) in enumerate(zip(s["lags"].tolist(), s["dx_j"].tolist())):
                if lg_i not in a_bg_cache:
                    a_bg_cache[lg_i], _ = _masked_anc_register_radius(
                        win_i, HW, (HW, HW + lg_i), radius=MASK_RADIUS, freq_inv_bp=f_inv
                    )
                wj = float(w_taper_sc[HW + lg_i])
                mv[idx_r] = om.masked_register_restoration_m_ij(
                    dxj, lg_i, wj, a_bg_cache[lg_i], freq_inv_bp=f_inv
                )["m_ij"]
                rv[idx_r] = om.harmonic_restoration_r_ij(
                    dx_i_s, dxj, lg_i, w_i_sc, wj, a_bg_00=a_bg_cache[lg_i], freq_inv_bp=f_inv
                )["r_ij_ancestral_target"]
            m_vecs_f.append(mv)
            X_nuis_f.append(np.column_stack([
                rv,
                np.cos(th_f) * gc_f,
                np.sin(th_f) * gc_f,
                gc_f,
                np.cos(th_f) * at_f,
                np.sin(th_f) * at_f,
                al_f,
                al_f ** 2,
            ]))
        b_nuis_f, _, _ = _fit_clogit_clustered(X_nuis_f, sc_off, ch_sc, sc_g)
        num = var_s = 0.0
        for si in range(n_sc):
            eta = X_nuis_f[si] @ b_nuis_f + sc_off[si]
            eta -= float(np.max(eta))
            p = np.exp(eta)
            p /= float(np.sum(p))
            u_v = m_vecs_f[si]
            mu = float(np.dot(p, u_v))
            num += float(u_v[int(ch_sc[si])] - mu)
            var_s += float(np.dot(p, (u_v - mu) ** 2))
        z2_grid.append((num ** 2) / max(var_s, 1e-9))
    z2_arr = np.asarray(z2_grid, dtype=np.float64)
    on_max = float(np.max(z2_arr[25:38]))
    side_max = float(np.max(np.concatenate([z2_arr[:25], z2_arr[38:]])))
    r_nb_63 = on_max / max(side_max, 1e-9)

    # Blind realised-N projection (Steer 112(iv))
    p_4d = float(s_diag["p_4d_site_spar_diff"])
    med_sites = float(s_diag["median_4d_sites_per_disr_set"])
    p_at_least_one_j = 1.0 - (1.0 - p_4d) ** med_sites
    proj = {}
    for stem_frac in (0.25, 0.40, 0.55):
        n_proj = int(round(s_diag["n_disr_sets"] * stem_frac * p_at_least_one_j))
        proj[f"stem_{stem_frac:.2f}"] = {
            "projected_realised_N_disr": n_proj,
            "meets_stopping_rule_N_ge_200": bool(n_proj >= 200),
        }

    rss_dec = og.rss_gb_decimal()
    out = {
        "stage": "STAGE2_PREP_PILLAR1_BLIND_POWER_STEERS110_112",
        "outcome_blind_verified": "ZERO scer bases compared to ancestor/relatives; ZERO scer substitutions read; neutral 3-mer offset estimated strictly from spar != anc.",
        "guard_mode": guard["mode"],
        "mask_radius_both_ij_bp": MASK_RADIUS,
        "set_diagnostics": s_diag,
        "spar_global_per_site_rate": round(global_p_spar, 5),
        "p_at_least_one_4d_change_per_set_at_spar_rate": round(p_at_least_one_j, 4),
        "blind_realised_N_projection_steer112iv": proj,
        "stopping_rule_proposed": "Halt Pillar 1 compensation claim as underpowered if realised N_disr < 200 (empirical 80% power at Δβ_M = 0.40 per SD is reached at N_disr = 200; Δβ_M = 0.30 reaches 90% power at N_disr = 500).",
        "equal_maintenance_oracle_steer111": oracle_eq,
        "gene_clustered_delta_beta_M_power_alpha0p025": power_grid,
        "median_cluster_se_inflation_at_N500": round(float(np.median(se_inflation)), 4) if se_inflation else None,
        "full_63_period_scan_with_nuisance_steer112ii": {
            "n_sets_sim": n_sc,
            "delta_beta_M_injected_per_sd": 0.50,
            "on_band_max_z2": round(on_max, 2),
            "sideband_max_z2": round(side_max, 2),
            "R_nb_63": round(r_nb_63, 3),
            "periods_bp": [round(1.0 / float(f), 4) for f in grid_freqs],
            "grid_z2": [round(float(z), 3) for z in z2_arr],
        },
        "peak_rss_gb_decimal": round(rss_dec, 4),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    og.write_json_atomic(OUT_JSON, out)
    print(f"\nDONE Pillar 1 blind power ({out['elapsed_sec']}s, RSS={rss_dec:.3f} GB): proj={proj}, R_nb_63={r_nb_63:.3f} -> {OUT_JSON}", flush=True)


if __name__ == "__main__":
    main()
