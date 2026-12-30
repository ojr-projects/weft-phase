#!/usr/bin/env python3
"""CP0 Gate G0.1: Synthetic Oracles (including Pass 3 Carry-Forward #2 sign-convention oracle).

Tests all 6 pre-registered synthetic oracles with ZERO real project data:
  1. Phase-locked 10.3-bp sinusoid -> S1 recovers P* in [10.0, 10.6] & R_nb >= 2.0
  2. Random-phase 10.3-bp sinusoid -> S_cross recovers P* in [10.0, 10.6] & R_nb >= 2.0
  3. Pure Gaussian noise (1,000 sims) -> naive alignment exhibits Rayleigh bias (~0.886 RMS),
     while 2-fold split-window cross-fit yields 0 +/- 2 SE
  4. Narrowband sideband oracle (Steers 3 & 11b) -> 10.3 bp PASSES (R_nb >= 2.0),
     while pure 8.25 bp and 12.5 bp sinusoids FAIL (R_nb < 0.5) for BOTH S_cross and S1
  5. Injected 10.8-bp coding amphipathic alpha-helix -> killed cleanly (p > 0.05) by
     synonymous-codon permutation null (1,000 perms)
  6. Sign-convention oracle for Claim (A) phase prediction (Pass 3 Carry-Forward #2):
     phi_pred = phi_dyad,WW - phi_mut-flank,WW (mod 2*pi) predicts phi_rate to within 5 deg of 0 deg
     across arbitrary dyad phases and arbitrary preferred rotational groove orientations.

Writes results/cp0_g01_synthetic.json.
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from dsp_core import (
    ALL_FREQS,
    F0,
    N_ON,
    ON_FREQS,
    SB_FREQS,
    _AA_TO_CODONS,
    _CODON_TABLE,
    channel_signals,
    encode_seqs,
    narrowband_metrics,
    s1_coeffs,
    scross_per_seq,
    shuffle_synonymous_codons,
    split_window_crossfit,
)

REPO_ROOT = Path(__file__).resolve().parent.parent
OUT_JSON = REPO_ROOT / "results" / "cp0_g01_synthetic.json"


def wrap_deg(rad: float) -> float:
    return float(np.degrees((rad + np.pi) % (2.0 * np.pi) - np.pi))


def main() -> None:
    rng = np.random.default_rng([2026, 12, 2, 101])
    t = np.arange(-73, 74, dtype=np.float64)
    results: dict = {"oracles": {}}

    # === Oracle 1: Phase-locked 10.3-bp sinusoid (S1) ===
    x1 = 0.25 * np.cos(2.0 * np.pi * F0 * t + 0.6)[None, :] + rng.standard_normal((2000, t.size))
    z1 = s1_coeffs(x1, t, ALL_FREQS)
    s1_spec = np.abs(z1.mean(axis=0)) ** 2
    p1_star = float(1.0 / ON_FREQS[int(np.argmax(s1_spec[:N_ON]))])
    r1_nb, d1_nb = narrowband_metrics(s1_spec[:N_ON], s1_spec[N_ON:])
    results["oracles"]["1_phase_locked_s1"] = {
        "P_star": round(p1_star, 4),
        "R_nb": round(r1_nb, 3),
        "delta_nb": round(d1_nb, 5),
        "pass": bool(10.0 <= p1_star <= 10.6 and r1_nb >= 2.0),
    }

    # === Oracle 2: Random-phase 10.3-bp sinusoid (S_cross vs S1) ===
    ph2 = rng.uniform(0, 2 * np.pi, (4000, 1))
    x2 = 0.35 * np.cos(2.0 * np.pi * F0 * t[None, :] + ph2) + rng.standard_normal((4000, t.size))
    sc2 = scross_per_seq(x2, t, ALL_FREQS).mean(axis=0).real
    p2_star = float(1.0 / ON_FREQS[int(np.argmax(sc2[:N_ON]))])
    r2_nb, d2_nb = narrowband_metrics(sc2[:N_ON], sc2[N_ON:])
    z2_s1 = np.abs(s1_coeffs(x2, t, ALL_FREQS).mean(axis=0)) ** 2
    r2_s1, _ = narrowband_metrics(z2_s1[:N_ON], z2_s1[N_ON:])
    results["oracles"]["2_random_phase_scross"] = {
        "P_star": round(p2_star, 4),
        "R_nb_scross": round(r2_nb, 3),
        "delta_nb_scross": round(d2_nb, 5),
        "R_nb_s1_control": round(r2_s1, 3),
        "pass": bool(10.0 <= p2_star <= 10.6 and r2_nb >= 2.0),
    }

    # === Oracle 3: Rayleigh bias proof (1,000 pure Gaussian + 1,000 AR(1) Markov rho=0.4 sims; Steer 17d: 2.0 SE) ===
    naive_vals = np.empty(1000)
    cf_vals = np.empty(1000)
    for i in range(1000):
        xn = rng.standard_normal((200, t.size))
        naive_vals[i], cf_vals[i] = split_window_crossfit(xn, t)
    cf_mean = float(cf_vals.mean())
    cf_se = float(cf_vals.std(ddof=1) / np.sqrt(cf_vals.size))
    naive_mean = float(naive_vals.mean())

    # AR(1) Markov noise (rho = 0.4)
    rho = 0.4
    naive_mk = np.empty(1000)
    cf_mk = np.empty(1000)
    s_eps = np.sqrt(1.0 - rho * rho)
    for i in range(1000):
        eps = rng.standard_normal((200, t.size))
        xm = np.empty_like(eps)
        xm[:, 0] = eps[:, 0]
        for j in range(1, t.size):
            xm[:, j] = rho * xm[:, j - 1] + s_eps * eps[:, j]
        naive_mk[i], cf_mk[i] = split_window_crossfit(xm, t)
    cf_mk_mean = float(cf_mk.mean())
    cf_mk_se = float(cf_mk.std(ddof=1) / np.sqrt(cf_mk.size))
    naive_mk_mean = float(naive_mk.mean())

    results["oracles"]["3_rayleigh_bias_proof"] = {
        "n_sims": 1000,
        "naive_mean_rms": round(naive_mean, 4),
        "theoretical_rayleigh_rms": round(float(np.sqrt(np.pi) / 2.0), 4),
        "crossfit_mean_rms": round(cf_mean, 5),
        "crossfit_se": round(cf_se, 5),
        "z_crossfit": round(cf_mean / cf_se, 3),
        "markov_ar1_rho": rho,
        "markov_naive_mean_rms": round(naive_mk_mean, 4),
        "markov_crossfit_mean_rms": round(cf_mk_mean, 5),
        "markov_crossfit_se": round(cf_mk_se, 5),
        "markov_z_crossfit": round(cf_mk_mean / cf_mk_se, 3),
        "tolerance_se": 2.0,
        "pass": bool(
            abs(naive_mean - np.sqrt(np.pi) / 2.0) < 0.015
            and abs(cf_mean) <= 2.0 * cf_se
            and abs(naive_mk_mean - np.sqrt(np.pi) / 2.0) < 0.015
            and abs(cf_mk_mean) <= 2.0 * cf_mk_se
        ),
    }

    # === Oracle 4: Narrowband sideband selectivity oracle (10.3 passes; 8.25 & 12.5 FAIL) ===
    sb_out = {}
    for period in (10.3, 8.25, 12.5):
        ph = rng.uniform(0, 2 * np.pi, (2000, 1))
        xr = np.cos(2.0 * np.pi * t[None, :] / period + ph)
        xl = np.cos(2.0 * np.pi * t[None, :] / period + 0.7)
        sc = scross_per_seq(xr, t, ALL_FREQS).mean(axis=0).real
        s1 = np.abs(s1_coeffs(xl, t, ALL_FREQS).mean(axis=0)) ** 2
        r_sc, d_sc = narrowband_metrics(sc[:N_ON], sc[N_ON:])
        r_s1, d_s1 = narrowband_metrics(s1[:N_ON], s1[N_ON:])
        sb_out[str(period)] = {"R_nb_scross": round(r_sc, 4), "R_nb_s1": round(r_s1, 4)}
    o4_pass = (
        sb_out["10.3"]["R_nb_scross"] >= 2.0
        and sb_out["10.3"]["R_nb_s1"] >= 2.0
        and sb_out["8.25"]["R_nb_scross"] < 0.5
        and sb_out["8.25"]["R_nb_s1"] < 0.5
        and sb_out["12.5"]["R_nb_scross"] < 0.5
        and sb_out["12.5"]["R_nb_s1"] < 0.5
    )
    results["oracles"]["4_narrowband_sideband_oracle"] = {"periods": sb_out, "pass": bool(o4_pass)}

    # === Oracle 5: 10.8-bp amphipathic alpha-helix killed by synonymous-codon null ===
    # Hydrophobic residues (L, I, V, F -> A/T-rich codon pos 2) placed every 3.6 aa (10.8 bp)
    hydro = ["L", "I", "V", "F"]
    polar = ["E", "K", "Q", "R", "D", "N", "S", "G"]
    n_seq, n_cod = 250, 49  # 49 codons = 147 bp
    codons_2d = np.empty((n_seq, n_cod), dtype="<U3")
    for m in range(n_seq):
        phase_aa = rng.uniform(0, 3.6)
        for c in range(n_cod):
            aa = rng.choice(hydro) if np.cos(2.0 * np.pi * (c + phase_aa) / 3.6) > 0.3 else rng.choice(polar)
            codons_2d[m, c] = rng.choice(_AA_TO_CODONS[aa])

    def scross_max_on(cod_arr: np.ndarray) -> float:
        seqs = ["".join(row) for row in cod_arr]
        codes = encode_seqs(seqs)
        ws, t_ws = channel_signals(codes)["W-S"]
        return float(scross_per_seq(ws, t_ws, ON_FREQS).mean(axis=0).real.max())

    obs_helix = scross_max_on(codons_2d)
    # Also verify that unstratified base-shuffled control WOULD call it significant (oracle-fail check!)
    flat_seqs = ["".join(row) for row in codons_2d]
    codes_obs = encode_seqs(flat_seqs)
    shuf_base_vals = np.empty(200)
    for b in range(200):
        perm_c = np.array([rng.permutation(row) for row in codes_obs], dtype=np.uint8)
        ws_b, t_ws = channel_signals(perm_c)["W-S"]
        shuf_base_vals[b] = float(scross_per_seq(ws_b, t_ws, ON_FREQS).mean(axis=0).real.max())
    p_naive_base = float((np.sum(shuf_base_vals >= obs_helix) + 1) / (shuf_base_vals.size + 1))

    # Synonymous-codon permutation null (1,000 perms)
    syn_vals = np.empty(1000)
    for b in range(1000):
        syn_vals[b] = scross_max_on(shuffle_synonymous_codons(codons_2d, rng))
    p_syn = float((np.sum(syn_vals >= obs_helix) + 1) / (syn_vals.size + 1))
    results["oracles"]["5_amphipathic_helix_synonymous_null"] = {
        "obs_scross_max_on": round(obs_helix, 4),
        "naive_base_perm_p": round(p_naive_base, 4),
        "synonymous_codon_perm_p": round(p_syn, 4),
        "n_syn_perms": 1000,
        "pass": bool(p_naive_base < 0.05 and p_syn > 0.05),
    }

    # === Oracle 6 (Pass 3 Carry-Forward #2): Claim (A) sign-convention oracle for phi_pred ===
    # Test 4 distinct combinations of (phi_dyad_true, phi_rate_true) including minor-in (0) & minor-out (pi) & asymmetric angles
    sign_checks = []
    case3_r_obs = None
    d_grid = np.arange(-73, 74, dtype=np.float64)
    f0_arr = np.array([F0])
    for idx_case, (phi_dyad_deg, phi_rate_deg) in enumerate([(0.0, 0.0), (180.0, 0.0), (40.0, 125.0), (-75.0, 160.0)]):
        phi_dyad = np.radians(phi_dyad_deg)
        phi_rate = np.radians(phi_rate_deg)
        # Dyad-centered WW-SS wave on extended coordinate [-200..+200]
        ext = np.arange(-200, 201, dtype=np.float64)
        ww_dyad_ext = np.cos(2.0 * np.pi * F0 * ext - phi_dyad)
        ww_dyad_core = ww_dyad_ext[127:274]  # [-73..+73]
        # Mutation rate r(d) = 1 + 0.4 * cos(2*pi*F0*d - phi_rate)
        probs = (1.0 + 0.4 * np.cos(2.0 * np.pi * F0 * d_grid - phi_rate))
        probs = probs / probs.sum()
        # Sample 50,000 mutations at offsets d from dyads; extract WW-SS flank centered at mutation u in [-73..+73]
        mut_d = rng.choice(d_grid.astype(int), size=50000, p=probs)
        counts = np.bincount(mut_d + 73, minlength=147).astype(np.float64)
        r_obs = counts / counts.mean() - 1.0
        if idx_case == 2:
            case3_r_obs = [round(float(v), 4) for v in r_obs]
        # Flank WW-SS around each mutation: ww_dyad_ext[200 + d + u]
        flank_idx = 200 + mut_d[:, None] + d_grid.astype(int)[None, :]
        ww_flank_mean = ww_dyad_ext[flank_idx].mean(axis=0)
        # Compute DFT phases with standard exp(-2j*pi*f*t) convention (note angle(Z) = -phi for cos(2*pi*f*t - phi)!)
        # Wait: cos(wt - phi) = 0.5*(e^{i(wt-phi)} + e^{-i(wt-phi)}), so sum cos(wt-phi)*e^{-iwt} ~ 0.5*e^{-i*phi}!
        # Thus phase phi = -angle(Z)!
        z_dyad = s1_coeffs(ww_dyad_core[None, :], d_grid, f0_arr, detrend=False)[0, 0]
        z_flank = s1_coeffs(ww_flank_mean[None, :], d_grid, f0_arr, detrend=False)[0, 0]
        z_rate = s1_coeffs(r_obs[None, :], d_grid, f0_arr, detrend=False)[0, 0]
        phi_dyad_hat = -np.angle(z_dyad)
        phi_flank_hat = -np.angle(z_flank)
        phi_rate_hat = -np.angle(z_rate)
        phi_pred = phi_dyad_hat - phi_flank_hat
        err_deg = wrap_deg(phi_rate_hat - phi_pred)
        a_rot = float(np.real(z_rate * np.exp(1j * phi_pred)))  # since z_rate ~ |Z| * exp(-i * phi_rate_hat)
        sign_checks.append({
            "true_phi_dyad_deg": phi_dyad_deg,
            "true_phi_rate_deg": phi_rate_deg,
            "phi_pred_deg": round(wrap_deg(phi_pred), 2),
            "phi_rate_hat_deg": round(wrap_deg(phi_rate_hat), 2),
            "err_deg": round(err_deg, 2),
            "A_rot_positive": bool(a_rot > 0.0),
        })
    results["oracles"]["6_claimA_phase_sign_oracle"] = {
        "convention": "phi_hat = -angle(sum x(t) h(t) exp(-2j*pi*f0*t)); phi_pred = phi_dyad - phi_mut_flank; A_rot = Re[Z_rate * exp(+i * phi_pred)]",
        "cases": sign_checks,
        "case3_sim_r_obs": case3_r_obs,
        "pass": bool(all(abs(c["err_deg"]) < 5.0 and c["A_rot_positive"] for c in sign_checks)),
    }

    results["all_passed"] = bool(all(v["pass"] for v in results["oracles"].values()))
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
