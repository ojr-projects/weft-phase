#!/usr/bin/env python3
"""Step 5: Tool-Wide Power Logic Probes (`DEV` ONLY).

Follows the variance-reduction / Fisher-information logic everywhere else it leads
within the design of `weft-phase`, checking BOTH empirical gain AND real-genome null
calibration for every probe:
  - Probe A: Uncapping `max_events` (80k/100k/120k -> all thinned) via fast `U @ P_m`
  - Probe B: Control band width (`+-[200,500]` vs `[200,1000]` vs `[200,1500]`),
             twin spacing (`min_twin_sep=150`), & IVW `w_i = K_i/(K_i+1)`
  - Probe C: Taper & radial envelope weighting (`DPSS NW=1.0`, `DPSS NW=0.6`,
             `Tukey(0.2)`, `Boxcar`, & empirical mouse dyad radial envelope A(|t|))
  - Probe D: Mechanistic diagnosis of HIV-1 broadband sideband failure (`R_nb < 2`)
  - Probe E: Optimal Track 1 donor weighting (event-weighted vs cap-2000 vs sqrt vs DL-IVW)
  - Probe F: Spatial thinning floor (`D_min = 200` vs `150` [zero overlap!] vs `100` bp)
             under 10-kb macro-block inference

Writes:
  - investigations/k_twins_power/results/design_power_probes.json
"""
from __future__ import annotations

import gzip
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from core import (
    ALL_FREQS,
    DEV_CHROMS,
    F0,
    F0_IDX,
    N_ON,
    T_STEP_146,
    T_STEP_147_HALF,
    build_custom_gls_matrix,
    build_offsets,
    encode_chrom_seq_and_k3,
    encode_windows_from_seqb,
    eval_ktwins_nested,
    extract_candidate_pools,
    is_held_out,
    is_vault_final,
    proj_gls_batch,
)
from data_loaders import (
    DATA_DIR,
    STAGED_DIR,
    T2_DIR,
    FastChainLiftOverSplit,
    load_1000g_germline_split,
    load_cfdna_ih02_split,
    load_hg38_split_and_masks,
    load_track1_somatic,
    load_track2_arm,
    load_track4_uv_arm,
)
from run_null_calibration import evaluate_null_reps, sample_disjoint_dev_sites
from weft_phase.dsp import (
    BASE_LUT,
    build_masked_gls_matrix,
    encode_seqs,
    greedy_thin_positions,
    load_mouse_templates,
    narrowband_metrics,
    s1_coeffs,
)

OUT_JSON = Path(__file__).resolve().parent / "results" / "design_power_probes.json"


def _strip_spec(res: dict) -> dict:
    out = {k: v for k, v in res.items() if k != "by_K"}
    out["by_K"] = {}
    for kl, kd in res.get("by_K", {}).items():
        kd_c = {k: v for k, v in kd.items() if k != "channels"}
        kd_c["channels"] = {
            ch: {k: v for k, v in cd.items() if k != "s1_spectrum"}
            for ch, cd in kd.get("channels", {}).items()
        }
        out["by_K"][kl] = kd_c
    return out


def probe_a_uncapping(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    t1_data: dict,
    cf_short: dict,
    cf_mono: dict,
    fast_lo: FastChainLiftOverSplit,
) -> dict:
    """Compare capped (1:1 & 1:8) vs uncapped (1:8, all thinned) on event-rich arms."""
    print("\n--- Probe A: Uncapping max_events (fast U @ P_m) ---", flush=True)
    specs = [
        ("SBS7a", t1_data["SBS7a"][0], t1_data["SBS7a"][1], 5.0, False, 120_000, 3100),
        ("SBS5", t1_data["SBS5"][0], t1_data["SBS5"][1], 5.0, False, 120_000, 3114),
        ("SBS40", t1_data["SBS40"][0], t1_data["SBS40"][1], 5.0, False, 120_000, 3115),
        ("cfDNA_Short_100_150_5pEnd", cf_short, None, 6.0, False, 80_000, 6201),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, None, 6.0, False, 80_000, 6202),
    ]
    pos_uv, half_uv = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    specs.append(("UV_CPD_Cellular_GSE119249", pos_uv, None, 6.0, half_uv, 80_000, 6001))
    pos_hiv, half_hiv, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    specs.append(("HIV1_293T_WT", pos_hiv, None, 12.0, half_hiv, 100_000, 4102))

    out = {}
    for arm, pos_d, grp_d, m_bp, is_h, cap_n, sd in specs:
        n_tot = sum(v.size for v in pos_d.values())
        t1 = time.time()
        r_cap = eval_ktwins_nested(
            hg38_dev, win_ok, pos_d, mask_radius=m_bp, is_half=is_h,
            k_values=(1, 8), groups_by_c=grp_d, max_events=cap_n, seed=sd, channels=("rank12",),
        )
        dt_cap = time.time() - t1

        t2 = time.time()
        r_uncap = eval_ktwins_nested(
            hg38_dev, win_ok, pos_d, mask_radius=m_bp, is_half=is_h,
            k_values=(1, 8), groups_by_c=grp_d, max_events=None, seed=sd, channels=("rank12",),
        )
        dt_uncap = time.time() - t2

        c1 = r_cap["by_K"]["1"]["channels"]["rank12"]
        c8 = r_cap["by_K"]["8"]["channels"]["rank12"]
        u8 = r_uncap["by_K"]["8"]["channels"]["rank12"]
        u1 = r_uncap["by_K"]["1"]["channels"]["rank12"]
        out[arm] = {
            "n_thinned_total": int(n_tot),
            "cap_n": int(cap_n),
            "n_matched_cap": int(r_cap["n_events_matched"]),
            "n_matched_uncap": int(r_uncap["n_events_matched"]),
            "runtime_cap_sec": round(dt_cap, 2),
            "runtime_uncap_sec": round(dt_uncap, 2),
            "cap_1to1": _strip_spec(r_cap)["by_K"]["1"]["channels"]["rank12"],
            "cap_1to8": _strip_spec(r_cap)["by_K"]["8"]["channels"]["rank12"],
            "uncap_1to1": _strip_spec(r_uncap)["by_K"]["1"]["channels"]["rank12"],
            "uncap_1to8": _strip_spec(r_uncap)["by_K"]["8"]["channels"]["rank12"],
            "snr_gain_uncap8_vs_cap1": round(u8["snr_z_f0"] / max(c1["snr_z_f0"], 1e-12), 4),
            "rnb_gain_uncap8_vs_cap1": round(u8["R_nb"] / max(c1["R_nb"], 1e-12), 4),
            "ci_ratio_uncap8_vs_cap1": round(u8["phi_ci95_width_deg"] / max(c1["phi_ci95_width_deg"], 1e-12), 4),
        }
        print(
            f"  {arm:28s} N={n_tot:7,d} ({dt_uncap:4.1f}s) | cap1 z={c1['snr_z_f0']:5.2f} Rnb={c1['R_nb']:5.2f} | "
            f"cap8 z={c8['snr_z_f0']:5.2f} Rnb={c8['R_nb']:5.2f} | uncap8 z={u8['snr_z_f0']:5.2f} ({out[arm]['snr_gain_uncap8_vs_cap1']:.2f}x) Rnb={u8['R_nb']:5.2f}",
            flush=True,
        )
    return out


def probe_b_band_and_ivw(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    t1_data: dict,
    cf_mono: dict,
    g1k: dict,
    fast_lo: FastChainLiftOverSplit,
) -> dict:
    """Test band width ([200,500], [200,1000], [200,1500]), spacing (sep=150), and IVW w=K/(K+1)."""
    print("\n--- Probe B: Control Band Width, Spacing & IVW ---", flush=True)
    pos_uv, half_uv = load_track4_uv_arm("UV_CPD_Cellular_GSE119249", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    pos_uvn, half_uvn = load_track4_uv_arm("UV_CPD_NakedDNA_GSE119249", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    arms = [
        ("SBS1", t1_data["SBS1"][0], t1_data["SBS1"][1], 5.0, False, 120_000, 3110),
        ("1000G_chr22_Rare_AC2_5_CpG", g1k["Rare_AC2_5_CpG"], None, 5.0, False, 80_000, 6702),
        ("SBS18", t1_data["SBS18"][0], t1_data["SBS18"][1], 5.0, False, 120_000, 3109),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, None, 6.0, False, 80_000, 6202),
        ("UV_CPD_Cellular_GSE119249", pos_uv, None, 6.0, half_uv, 80_000, 6001),
        ("UV_CPD_NakedDNA_GSE119249", pos_uvn, None, 6.0, half_uvn, 80_000, 6003),
    ]
    configs = [
        ("band500_unspaced_eq", 500, 0, False),
        ("band1000_unspaced_eq", 1000, 0, False),
        ("band1500_unspaced_eq", 1500, 0, False),
        ("band1500_spaced150_eq", 1500, 150, False),
        ("band500_unspaced_ivw", 500, 0, True),
        ("band1500_unspaced_ivw", 1500, 0, True),
    ]
    out = {}
    for arm, pos_d, grp_d, m_bp, is_h, cap_n, sd in arms:
        out[arm] = {}
        for cname, dmax, sep, ivw in configs:
            res = eval_ktwins_nested(
                hg38_dev, win_ok, pos_d, mask_radius=m_bp, is_half=is_h,
                k_values=(1, 8, "all"), d_min=200, d_max=dmax, min_twin_sep=sep,
                groups_by_c=grp_d, max_events=cap_n, ivw=ivw, seed=sd, channels=("rank12",),
            )
            out[arm][cname] = {
                "n_matched": res["n_events_matched"],
                "K8": _strip_spec(res)["by_K"]["8"]["channels"]["rank12"],
                "Keff8": res["by_K"]["8"]["K_eff_mean"],
                "Kall": _strip_spec(res)["by_K"]["all"]["channels"]["rank12"],
                "Keff_all": res["by_K"]["all"]["K_eff_mean"],
            }
        b5 = out[arm]["band500_unspaced_eq"]["K8"]
        b15 = out[arm]["band1500_unspaced_eq"]["K8"]
        b15i = out[arm]["band1500_unspaced_ivw"]["K8"]
        print(
            f"  {arm:28s} | [200,500] Keff={out[arm]['band500_unspaced_eq']['Keff8']:4.2f} z={b5['snr_z_f0']:5.2f} Rnb={b5['R_nb']:5.2f} | "
            f"[200,1500] Keff={out[arm]['band1500_unspaced_eq']['Keff8']:4.2f} z={b15['snr_z_f0']:5.2f} Rnb={b15['R_nb']:5.2f} | "
            f"IVW z={b15i['snr_z_f0']:5.2f} Rnb={b15i['R_nb']:5.2f}",
            flush=True,
        )
    return out


def measure_mouse_dyad_radial_envelope() -> np.ndarray:
    """Measure exact empirical radial rotational amplitude A(|t|) on mouse GSE82127 DEV dyads."""
    mm_seqs: dict[str, str] = {}
    cur = None
    buf: list[str] = []
    keep_cur = False
    dev_m = set(DEV_CHROMS["mouse"])
    with gzip.open(DATA_DIR / "ref" / "mm9_dev.fa.gz", "rt", encoding="ascii", errors="ignore") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None and keep_cur:
                    mm_seqs[cur] = "".join(buf)
                cur = line[1:].split()[0]
                buf = []
                keep_cur = (not is_vault_final("mouse", cur)) and (cur in dev_m)
            elif keep_cur:
                buf.append(line.strip().upper())
        if cur is not None and keep_cur:
            mm_seqs[cur] = "".join(buf)

    def _load_mm(path: Path) -> dict[str, np.ndarray]:
        d = {c: [] for c in dev_m}
        with gzip.open(path, "rt", encoding="ascii", errors="ignore") as fh:
            next(fh)
            for line in fh:
                p = line.rstrip("\n").split("\t")
                c = p[0]
                if is_vault_final("mouse", c) or c not in dev_m:  # VERY FIRST GUARD
                    continue
                d[c].append(int(p[1]))
        return {c: np.array(v, dtype=np.int64) for c, v in d.items()}

    mm_d = _load_mm(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz")
    mm_c = _load_mm(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz")
    tmpls = load_mouse_templates()
    w12_c = tmpls[5]["w12"].conj()
    lut = np.zeros(17, dtype=np.complex128)
    lut[:16] = w12_c

    mean_d = np.zeros(146, dtype=np.complex128)
    mean_c = np.zeros(146, dtype=np.complex128)
    nd = nc = 0
    bs = 40000
    for c in sorted(dev_m):
        if is_vault_final("mouse", c):
            continue
        s = mm_seqs[c]
        for is_d, arr in ((True, mm_d[c]), (False, mm_c[c])):
            for st in range(0, arr.size, bs):
                enc = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in arr[st : min(st + bs, arr.size)]])
                b0, b1 = enc[:, :-1], enc[:, 1:]
                dinuc = np.where((b0 < 4) & (b1 < 4), b0.astype(np.int16) * 4 + b1.astype(np.int16), 16)
                U = lut[dinuc]
                if is_d:
                    mean_d += U.sum(axis=0)
                    nd += U.shape[0]
                else:
                    mean_c += U.sum(axis=0)
                    nc += U.shape[0]
    diff = mean_d / nd - mean_c / nc
    # Demodulate at F0 and smooth symmetrically over +/-5 bp bins to get smooth radial envelope A(|t|)
    demod = diff * np.exp(-2j * np.pi * F0 * T_STEP_146)
    amp_raw = np.abs(demod)
    # Symmetrize and smooth with 11-bp moving average (clipped >= 0.1 * max so edge weights stay positive)
    amp_sym = 0.5 * (amp_raw + amp_raw[::-1])
    ker = np.ones(11, dtype=np.float64) / 11.0
    env = np.convolve(np.pad(amp_sym, 5, mode="edge"), ker, mode="valid")
    env = np.maximum(env, 0.10 * float(np.max(env)))
    env /= float(np.mean(env))
    return env


def probe_c_tapers_and_envelope(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    t1_data: dict,
    cf_mono: dict,
    g1k: dict,
    fast_lo: FastChainLiftOverSplit,
) -> dict:
    """Compare DPSS NW=1.0, DPSS NW=0.6, Tukey(0.2), Boxcar, and Empirical Mouse Radial Envelope."""
    print("\n--- Probe C: Taper & Radial Envelope Weighting ---", flush=True)
    env_146 = measure_mouse_dyad_radial_envelope()
    # Map 146-step envelope smoothly to 147-step (half-int) if needed
    env_147 = np.interp(T_STEP_147_HALF, T_STEP_146, env_146)
    print(f"  Mouse dyad radial envelope A(|t|): center={env_146[73]:.3f}, mid(|36|)={env_146[36]:.3f}, edge(|72|)={env_146[0]:.3f}", flush=True)

    taper_specs = [
        ("dpss_nw1.0", "dpss", 1.0, False),
        ("dpss_nw0.6", "dpss", 0.6, False),
        ("tukey_0.2", "tukey02", 1.0, False),
        ("boxcar", "boxcar", 1.0, False),
        ("emp_dyad_env", "custom", 1.0, True),
    ]

    # 1. Synthetic G0.1 narrowband sideband & 3-bp coding oracle check
    oracle = {}
    for tname, tp, nw, use_env in taper_specs:
        P_o = build_custom_gls_matrix(
            T_STEP_146, ALL_FREQS, mask_radius=5.0,
            weights=(env_146 if use_env else None), taper=tp, nw=nw,
        )
        # Pure sinusoids at 10.3, 8.25, 12.5, 3.0 bp
        oracle[tname] = {}
        for per in (10.3, 8.25, 12.5, 3.0):
            sig = np.cos(2.0 * np.pi * T_STEP_146 / per)
            spec = np.abs(sig @ P_o) ** 2
            rnb, _ = narrowband_metrics(spec[:N_ON], spec[N_ON:])
            oracle[tname][f"Rnb_{per}bp"] = round(rnb, 3)

    # 2. 200-rep real-genome null calibration check (M=5, K=8) across tapers
    sites_200k, _ = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=200_000, cpg_only=False, seed=21099)
    tmpls = load_mouse_templates()
    w12_5 = tmpls[5]["w12"].conj()
    null_cal = {}
    # Pre-extract pools once on sites_200k so every taper tests identical sites+twins!
    offs = build_offsets(200, 500)
    rng_p = np.random.default_rng(7701)
    chroms = sorted(c for c in sites_200k if not is_held_out("human", c))
    pools_by_c = {}
    sites_kept = {}
    mb_list = []
    for ci, c in enumerate(chroms):
        ps = sites_200k[c]
        s = hg38_dev[c]
        seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
        pls, _ = extract_candidate_pools(ps, seq_b, k2, k3, win_ok[c], False, offs, rng_p, match_mode="3mer", max_pool=16)
        keep = [i for i, pl in enumerate(pls) if pl.size >= 1]
        sites_kept[c] = ps[keep]
        pools_by_c[c] = [pls[i][:8] for i in keep]
        mb_list.append(ci * 1_000_000 + (sites_kept[c] // 10_000))
    mb_all = np.concatenate(mb_list)

    seq_b_cache = {c: BASE_LUT[np.frombuffer(hg38_dev[c].encode("ascii", errors="replace"), dtype=np.uint8)] for c in chroms}
    for tname, tp, nw, use_env in taper_specs:
        P_m = build_custom_gls_matrix(
            T_STEP_146, ALL_FREQS, mask_radius=5.0,
            weights=(env_146 if use_env else None), taper=tp, nw=nw,
        )
        dz_list = []
        ke_list = []
        for c in chroms:
            ps = sites_kept[c]
            pls = pools_by_c[c]
            sb_c = seq_b_cache[c]
            for st in range(0, ps.size, 10000):
                en = min(st + 10000, ps.size)
                pb, plb = ps[st:en], pls[st:en]
                zev = proj_gls_batch(encode_windows_from_seqb(sb_c, pb, 74), P_m, [w12_5])[0]
                lens = np.array([pl.size for pl in plb], dtype=np.int64)
                flat = np.concatenate(plb)
                u_tw, inv_tw = np.unique(flat, return_inverse=True)
                ztw = proj_gls_batch(encode_windows_from_seqb(sb_c, u_tw, 74), P_m, [w12_5])[0][inv_tw]
                csum = np.zeros((flat.size + 1, ALL_FREQS.size), dtype=np.complex128)
                np.cumsum(ztw, axis=0, out=csum[1:])
                offs_e = np.zeros(len(plb) + 1, dtype=np.int64)
                np.cumsum(lens, out=offs_e[1:])
                zctrl = (csum[offs_e[1:]] - csum[offs_e[:-1]]) / lens[:, None]
                dz_list.append((zev - zctrl).astype(np.complex64))
                ke_list.append(lens.astype(np.int16))
        null_res = evaluate_null_reps(
            mb_all, {"8": np.vstack(dz_list)}, {"8": np.concatenate(ke_list)}, ["8"],
            n_reps=100, cluster_mode="macroblock", seed=7799,
        )
        null_cal[tname] = null_res["by_K"]["8"]

    # 3. Real DEV arms across tapers at K=8
    pos_pfv, h_pfv, _ = load_track2_arm("PFV_Cellular_WT_hg38", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    pos_mlv, h_mlv, _ = load_track2_arm("MLV_K562_WT", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    real_specs = [
        ("SBS17b", t1_data["SBS17b"][0], t1_data["SBS17b"][1], 5.0, False, 120_000, 3104),
        ("SBS18", t1_data["SBS18"][0], t1_data["SBS18"][1], 5.0, False, 120_000, 3109),
        ("SBS4_LiverICGC", t1_data["SBS4_LiverICGC"][0], t1_data["SBS4_LiverICGC"][1], 5.0, False, 120_000, 3113),
        ("PFV_Cellular_WT_hg38", pos_pfv, None, 12.0, h_pfv, 100_000, 4100),
        ("MLV_K562_WT", pos_mlv, None, 12.0, h_mlv, 100_000, 4101),
        ("cfDNA_Mono_160_175_Midpoint", cf_mono, None, 6.0, False, 80_000, 6202),
        ("1000G_chr22_Rare_AC2_5_nonCpG", g1k["Rare_AC2_5_nonCpG"], None, 5.0, False, 80_000, 6700),
    ]
    arm_cmp = {}
    for arm, pos_d, grp_d, m_bp, is_h, cap_n, sd in real_specs:
        arm_cmp[arm] = {}
        t_coord = T_STEP_147_HALF if is_h else T_STEP_146
        env_u = env_147 if is_h else env_146
        for tname, tp, nw, use_env in taper_specs:
            P_m = build_custom_gls_matrix(
                t_coord, ALL_FREQS, mask_radius=m_bp,
                weights=(env_u if use_env else None), taper=tp, nw=nw,
            )
            res = eval_ktwins_nested(
                hg38_dev, win_ok, pos_d, mask_radius=m_bp, is_half=is_h,
                k_values=(8,), groups_by_c=grp_d, max_events=cap_n, seed=sd, P_mat=P_m, channels=("rank12",),
            )
            arm_cmp[arm][tname] = _strip_spec(res)["by_K"]["8"]["channels"]["rank12"]
        d1 = arm_cmp[arm]["dpss_nw1.0"]
        d06 = arm_cmp[arm]["dpss_nw0.6"]
        bx = arm_cmp[arm]["boxcar"]
        ev = arm_cmp[arm]["emp_dyad_env"]
        print(
            f"  {arm:28s} | dpss1.0 z={d1['snr_z_f0']:5.2f} R={d1['R_nb']:5.2f} | "
            f"dpss0.6 z={d06['snr_z_f0']:5.2f} R={d06['R_nb']:5.2f} | "
            f"boxcar z={bx['snr_z_f0']:5.2f} R={bx['R_nb']:5.2f} | "
            f"emp_env z={ev['snr_z_f0']:5.2f} R={ev['R_nb']:5.2f}",
            flush=True,
        )

    return {
        "mouse_dyad_radial_envelope_146": [round(float(x), 4) for x in env_146],
        "synthetic_oracle": oracle,
        "null_calibration_100reps_K8": null_cal,
        "real_arms_K8": arm_cmp,
    }


def probe_d_hiv1_broadband(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit,
) -> dict:
    """Mechanistically diagnose HIV1_293T_WT broadband sideband elevation (R_nb < 2)."""
    print("\n--- Probe D: HIV-1 Broadband Sideband Diagnosis ---", flush=True)
    pos_hiv, is_h, _ = load_track2_arm("HIV1_293T_WT", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    pos_hela, is_hh, _ = load_track2_arm("HIV1_HeLa_All_Matched", "DEV", hg38_dev, win_ok, fast_lo=fast_lo)
    out = {}
    for arm, pos_d, ih in (("HIV1_293T_WT", pos_hiv, is_h), ("HIV1_HeLa_All_Matched", pos_hela, is_hh)):
        out[arm] = {}
        t_coord = T_STEP_147_HALF if ih else T_STEP_146
        variants = [
            ("unmatched_1to1_deg2", 1, 500, "unmatched", 2),
            ("3mer_1to8_deg2", 8, 500, "3mer", 2),
            ("3mer_1to8_deg3", 8, 500, "3mer", 3),
            ("3mer_1to8_deg4", 8, 500, "3mer", 4),
            ("3mer_1to8_band250_deg2", 8, 250, "3mer", 2),
        ]
        for vname, kv, dmax, mm, deg in variants:
            P_m = build_custom_gls_matrix(t_coord, ALL_FREQS, mask_radius=12.0, taper="dpss", nw=1.0, detrend_deg=deg)
            res = eval_ktwins_nested(
                hg38_dev, win_ok, pos_d, mask_radius=12.0, is_half=ih,
                k_values=(kv,), d_min=200, d_max=dmax, match_mode=mm,
                max_events=100_000, seed=4102, P_mat=P_m, channels=("rank12",),
            )
            cd = res["by_K"][str(kv)]["channels"]["rank12"]
            spec = np.array(cd["s1_spectrum"])
            max_on = float(np.max(spec[:N_ON]))
            max_sb_hi = float(np.max(spec[N_ON : N_ON + 25]))  # [7.5, 9.0] bp
            max_sb_lo = float(np.max(spec[N_ON + 25 :]))       # [11.5, 13.5] bp
            out[arm][vname] = {
                "snr_z_f0": cd["snr_z_f0"],
                "R_nb": cd["R_nb"],
                "P_star_bp": cd["P_star_bp"],
                "p_FWER": cd["p_FWER"],
                "max_ON": round(max_on, 6),
                "max_SB_7p5_9p0": round(max_sb_hi, 6),
                "max_SB_11p5_13p5": round(max_sb_lo, 6),
                "phi_pred_deg": cd["phi_pred_deg"],
            }
            print(
                f"  {arm:22s} {vname:23s} | z={cd['snr_z_f0']:5.2f} P*={cd['P_star_bp']:5.2f} Rnb={cd['R_nb']:4.2f} | "
                f"ON={max_on:.5f} SB_hi={max_sb_hi:.5f} SB_lo={max_sb_lo:.5f}",
                flush=True,
            )
    return out


def probe_e_donor_weighting(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    t1_data: dict,
) -> dict:
    """Measure between-donor heterogeneity tau^2 and test DL-IVW / capped donor weights on DEV & skewed null."""
    print("\n--- Probe E: Track 1 Donor Weighting (Event vs Cap-2000 vs Sqrt vs DL-IVW) ---", flush=True)
    tmpls = load_mouse_templates()
    w12_c = tmpls[5]["w12"].conj()
    P_m = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=5.0, taper="dpss")
    F = ALL_FREQS.size
    offs = build_offsets(200, 500)

    arms = ["SBS17b", "SBS7a", "SBS18", "SBS4_LungNonPCAWG", "SBS4_LiverICGC", "SBS5", "SBS40", "SBS12"]
    out = {"arms": {}, "null_check_D120": {}}

    for ai, arm in enumerate(arms):
        pos_by_c, grp_by_c = t1_data[arm]
        rng = np.random.default_rng(3200 + ai)
        chroms = sorted(c for c in pos_by_c if not is_held_out("human", c))
        all_p, all_d, all_c = [], [], []
        for ci, c in enumerate(chroms):
            pa = pos_by_c[c]
            if pa.size:
                all_p.append(pa)
                all_d.append(grp_by_c[c])
                all_c.append(np.full(pa.size, ci, dtype=np.int32))
        p_all = np.concatenate(all_p)
        d_all = np.concatenate(all_d)
        c_all = np.concatenate(all_c)
        if p_all.size > 120_000:
            ix = np.sort(rng.choice(p_all.size, size=120_000, replace=False))
            p_all, d_all, c_all = p_all[ix], d_all[ix], c_all[ix]

        uniq_d, d_inv = np.unique(d_all, return_inverse=True)
        D = uniq_d.size
        donor_z_sum = np.zeros((D, F), dtype=np.complex128)
        donor_n = np.zeros(D, dtype=np.float64)
        ev_sq_sum = 0.0
        ev_sum = 0.0 + 0.0j
        n_tot = 0

        for ci, c in enumerate(chroms):
            mc = (c_all == ci)
            if not np.any(mc):
                continue
            ps = p_all[mc]
            ds = d_inv[mc]
            s = hg38_dev[c]
            seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
            pls, _ = extract_candidate_pools(ps, seq_b, k2, k3, win_ok[c], False, offs, rng, match_mode="3mer", max_pool=8)
            keep = [i for i, pl in enumerate(pls) if pl.size >= 1]
            if not keep:
                continue
            ps = ps[keep]
            ds = ds[keep]
            pls = [pls[i] for i in keep]
            for st in range(0, ps.size, 8000):
                en = min(st + 8000, ps.size)
                pb, db, plb = ps[st:en], ds[st:en], pls[st:en]
                zev = proj_gls_batch(encode_windows_from_seqb(seq_b, pb, 74), P_m, [w12_c])[0]
                lens = np.array([pl.size for pl in plb], dtype=np.int64)
                flat = np.concatenate(plb)
                u_tw, inv_tw = np.unique(flat, return_inverse=True)
                ztw = proj_gls_batch(encode_windows_from_seqb(seq_b, u_tw, 74), P_m, [w12_c])[0][inv_tw]
                csum = np.zeros((flat.size + 1, F), dtype=np.complex128)
                np.cumsum(ztw, axis=0, out=csum[1:])
                offs_e = np.zeros(len(plb) + 1, dtype=np.int64)
                np.cumsum(lens, out=offs_e[1:])
                zctrl = (csum[offs_e[1:]] - csum[offs_e[:-1]]) / lens[:, None]
                dz = zev - zctrl
                np.add.at(donor_z_sum, db, dz)
                np.add.at(donor_n, db, 1.0)
                n_tot += pb.size
                ev_sum += complex(np.sum(dz[:, F0_IDX]))
                ev_sq_sum += float(np.sum(np.abs(dz[:, F0_IDX]) ** 2))

        ok_d = donor_n >= 1
        dz_sum = donor_z_sum[ok_d]
        dn = donor_n[ok_d]
        Dk = dn.size
        mu_d = dz_sum / dn[:, None]  # per-donor mean spectrum
        sigma2_e = float(ev_sq_sum / max(n_tot, 1) - abs(ev_sum / max(n_tot, 1)) ** 2)
        v_d = sigma2_e / dn  # within-donor sampling variance of mu_d

        # Estimate tau^2 via DerSimonian-Laird across complex 2-df donor means at F0
        w_fe = 1.0 / v_d
        mu_fe = np.sum(w_fe * mu_d[:, F0_IDX]) / np.sum(w_fe)
        Q = float(np.sum(w_fe * (np.abs(mu_d[:, F0_IDX] - mu_fe) ** 2)))
        df_q = max(Dk - 1, 1)
        C_dl = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
        tau2 = max(0.0, (Q - df_q) / max(C_dl, 1e-12))
        I2 = max(0.0, (Q - df_q) / max(Q, 1e-12))

        schemes = {
            "event_n_d": dn,
            "cap_2000": np.minimum(dn, 2000.0),
            "sqrt_n_d": np.sqrt(dn),
            "dl_ivw": 1.0 / (v_d + tau2),
        }
        signs = rng.choice(np.array([-1.0, 1.0]), size=(1000, Dk))
        arm_res = {"n_donors": Dk, "kish_N_eff": round(float((dn.sum() ** 2) / np.sum(dn ** 2)), 2), "sigma2_e": round(sigma2_e, 6), "tau2_dl": round(tau2, 7), "I2": round(I2, 4), "schemes": {}}
        for sname, w_s in schemes.items():
            Z_w = mu_d * w_s[:, None]
            wtot = float(w_s.sum())
            zb = Z_w.sum(axis=0) / wtot
            s1 = np.abs(zb) ** 2
            rnb, _ = narrowband_metrics(s1[:N_ON], s1[N_ON:])
            ps1 = np.abs((signs @ Z_w) / wtot) ** 2
            pfw = float((1 + np.sum(np.max(ps1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / 1001.0)
            vc = float(np.sum(np.abs(Z_w[:, F0_IDX]) ** 2)) / (wtot ** 2)
            snrz = float(abs(zb[F0_IDX]) / np.sqrt(max(vc, 1e-18)))
            arm_res["schemes"][sname] = {"snr_z_f0": round(snrz, 4), "R_nb": round(rnb, 4), "p_FWER": round(pfw, 5), "kish_eff_w": round(float((wtot ** 2) / np.sum(w_s ** 2)), 2)}
        out["arms"][arm] = arm_res
        se_ev = arm_res["schemes"]["event_n_d"]
        se_dl = arm_res["schemes"]["dl_ivw"]
        se_sq = arm_res["schemes"]["sqrt_n_d"]
        print(
            f"  {arm:18s} D={Dk:4d} I2={I2:.2f} | event z={se_ev['snr_z_f0']:5.2f} R={se_ev['R_nb']:5.2f} | "
            f"sqrt z={se_sq['snr_z_f0']:5.2f} R={se_sq['R_nb']:5.2f} | DL-IVW z={se_dl['snr_z_f0']:5.2f} R={se_dl['R_nb']:5.2f}",
            flush=True,
        )

    # Skewed donor null calibration check under each weighting scheme (200 disjoint reps, D=120)
    sites_200k, _ = sample_disjoint_dev_sites(hg38_dev, win_ok, n_total=200_000, cpg_only=False, seed=21098)
    rng_n = np.random.default_rng(8801)
    dz_all = []
    for c in sorted(sites_200k):
        ps = sites_200k[c]
        s = hg38_dev[c]
        seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
        pls, _ = extract_candidate_pools(ps, seq_b, k2, k3, win_ok[c], False, offs, rng_n, match_mode="3mer", max_pool=8)
        keep = [i for i, pl in enumerate(pls) if pl.size >= 1]
        ps = ps[keep]
        pls = [pls[i][:8] for i in keep]
        for st in range(0, ps.size, 10000):
            en = min(st + 10000, ps.size)
            pb, plb = ps[st:en], pls[st:en]
            zev = proj_gls_batch(encode_windows_from_seqb(seq_b, pb, 74), P_m, [w12_c])[0]
            lens = np.array([pl.size for pl in plb], dtype=np.int64)
            flat = np.concatenate(plb)
            u_tw, inv_tw = np.unique(flat, return_inverse=True)
            ztw = proj_gls_batch(encode_windows_from_seqb(seq_b, u_tw, 74), P_m, [w12_c])[0][inv_tw]
            csum = np.zeros((flat.size + 1, F), dtype=np.complex128)
            np.cumsum(ztw, axis=0, out=csum[1:])
            offs_e = np.zeros(len(plb) + 1, dtype=np.int64)
            np.cumsum(lens, out=offs_e[1:])
            zctrl = (csum[offs_e[1:]] - csum[offs_e[:-1]]) / lens[:, None]
            dz_all.append((zev - zctrl).astype(np.complex64))
    dz_mat = np.vstack(dz_all)
    perm_n = rng_n.permutation(dz_mat.shape[0])
    slices_n = np.array_split(perm_n, 200)
    w_d = rng_n.lognormal(0.0, 0.9, size=120)
    w_d /= w_d.sum()
    signs_n = rng_n.choice(np.array([-1.0, 1.0]), size=(1000, 120))
    for sname in ("event_n_d", "cap_2000", "sqrt_n_d", "dl_ivw"):
        pfw_l = []
        snr_l = []
        for sl in slices_n:
            d_ids = rng_n.choice(120, size=sl.size, p=w_d)
            Zs = dz_mat[sl].astype(np.complex128)
            dz_s = np.zeros((120, F), dtype=np.complex128)
            dn = np.zeros(120, dtype=np.float64)
            np.add.at(dz_s, d_ids, Zs)
            np.add.at(dn, d_ids, 1.0)
            ok_d = dn >= 1
            dn_o = dn[ok_d]
            mu_d = dz_s[ok_d] / dn_o[:, None]
            if sname == "event_n_d":
                ws = dn_o
            elif sname == "cap_2000":
                ws = np.minimum(dn_o, 2000.0)
            elif sname == "sqrt_n_d":
                ws = np.sqrt(dn_o)
            else:
                v_d = 1.0 / dn_o
                ws = 1.0 / v_d  # tau2=0 under null -> event_n_d; also test empirical Q
                mu0 = np.sum(ws * mu_d[:, F0_IDX]) / np.sum(ws)
                s2_e = float(np.mean(np.abs(Zs[:, F0_IDX]) ** 2))
                vd = s2_e / dn_o
                wfe = 1.0 / vd
                q = float(np.sum(wfe * np.abs(mu_d[:, F0_IDX] - np.sum(wfe * mu_d[:, F0_IDX]) / np.sum(wfe)) ** 2))
                cdl = float(np.sum(wfe) - np.sum(wfe ** 2) / np.sum(wfe))
                t2 = max(0.0, (q - (dn_o.size - 1)) / max(cdl, 1e-12))
                ws = 1.0 / (vd + t2)
            Zw = mu_d * ws[:, None]
            wt = float(ws.sum())
            zb = Zw.sum(axis=0) / wt
            s1 = np.abs(zb) ** 2
            sg = signs_n[:, : dn_o.size]
            ps1 = np.abs((sg @ Zw) / wt) ** 2
            pfw_l.append(float((1 + np.sum(np.max(ps1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / 1001.0))
            vc = float(np.sum(np.abs(Zw[:, F0_IDX]) ** 2)) / (wt ** 2)
            snr_l.append(float(abs(zb[F0_IDX]) / np.sqrt(max(vc, 1e-18))))
        out["null_check_D120"][sname] = {
            "reject_rate_pFWER_le_005": round(float(np.mean(np.array(pfw_l) <= 0.05)), 4),
            "lambda_S1": round(float(np.median(np.array(snr_l) ** 2) / math.log(2.0)), 4),
        }
    return out


def probe_f_thinning_floor(
    hg38_dev: dict[str, str],
    win_ok: dict[str, np.ndarray],
    fast_lo: FastChainLiftOverSplit,
) -> dict:
    """Test D_min in {200, 150, 100} bp on dense Track 2 arms + 100-rep macro-block real-genome null."""
    print("\n--- Probe F: Spatial Thinning Floor (D_min = 200 vs 150 vs 100 bp) ---", flush=True)
    out = {"null_calibration_100reps": {}, "dense_arms": {}}

    # 1. Real-genome null calibration at stride = 200, 150, 100 bp inside 10-kb macro-blocks
    tmpls = load_mouse_templates()
    w12_c = tmpls[12]["w12"].conj()
    P_m = build_masked_gls_matrix(T_STEP_146, ALL_FREQS, mask_radius=12.0, taper="dpss")
    offs = build_offsets(200, 500)
    F = ALL_FREQS.size

    for d_min in (200, 150, 100):
        rng = np.random.default_rng(9100 + d_min)
        # Sample ~150k sites at exact spacing >= d_min (contiguous blocks of 10 kb separated, or chrom-wide)
        # To preserve realistic density per 10-kb block, sample from contiguous 10-kb blocks at spacing d_min!
        chroms = sorted(c for c in DEV_CHROMS["human"] if not is_held_out("human", c))
        mb_list, dz_list, ke_list = [], [], []
        for ci, c in enumerate(chroms):
            s = hg38_dev[c]
            wm = win_ok[c]
            L_c = len(s)
            # Take every 3rd 10-kb block (or dense sites) across chrom so total ~150k sites
            pts_l = []
            for b_st in range(10000, L_c - 10000, 30000):
                cands = np.arange(b_st, b_st + 9800, d_min, dtype=np.int64)
                cands = cands[wm[cands]]
                if cands.size:
                    pts_l.append(cands)
            if not pts_l:
                continue
            ps = np.concatenate(pts_l)
            if ps.size > 20000:
                # Keep contiguous 10-kb blocks up to 20k sites (do NOT thin by random subsample!)
                ps = ps[:20000]
            seq_b, k2, k3 = encode_chrom_seq_and_k3(s)
            pls, _ = extract_candidate_pools(ps, seq_b, k2, k3, wm, False, offs, rng, match_mode="3mer", max_pool=8)
            keep = [i for i, pl in enumerate(pls) if pl.size >= 1]
            ps = ps[keep]
            pls = [pls[i][:8] for i in keep]
            mb_list.append(ci * 1_000_000 + (ps // 10_000))
            for st in range(0, ps.size, 8000):
                en = min(st + 8000, ps.size)
                pb, plb = ps[st:en], pls[st:en]
                zev = proj_gls_batch(encode_windows_from_seqb(seq_b, pb, 74), P_m, [w12_c])[0]
                lens = np.array([pl.size for pl in plb], dtype=np.int64)
                flat = np.concatenate(plb)
                u_tw, inv_tw = np.unique(flat, return_inverse=True)
                ztw = proj_gls_batch(encode_windows_from_seqb(seq_b, u_tw, 74), P_m, [w12_c])[0][inv_tw]
                csum = np.zeros((flat.size + 1, F), dtype=np.complex128)
                np.cumsum(ztw, axis=0, out=csum[1:])
                offs_e = np.zeros(len(plb) + 1, dtype=np.int64)
                np.cumsum(lens, out=offs_e[1:])
                zctrl = (csum[offs_e[1:]] - csum[offs_e[:-1]]) / lens[:, None]
                dz_list.append((zev - zctrl).astype(np.complex64))
                ke_list.append(lens.astype(np.int16))
        mb_all = np.concatenate(mb_list)
        # Partition at macro-block level (not site level!) so dense co-occurring sites stay in the same block!
        u_mbs = np.unique(mb_all)
        rng.shuffle(u_mbs)
        mb_slices = np.array_split(u_mbs, 100)
        dz_mat = np.vstack(dz_list)
        p_fwer_a, p_f0_a, snr_a = [], [], []
        for sl_mb in mb_slices:
            mask_r = np.isin(mb_all, sl_mb)
            um, inv_m = np.unique(mb_all[mask_r], return_inverse=True)
            B = um.size
            Zs = dz_mat[mask_r].astype(np.complex128)
            mz = np.zeros((B, F), dtype=np.complex128)
            np.add.at(mz, inv_m, Zs)
            n_r = Zs.shape[0]
            zb = mz.sum(axis=0) / n_r
            s1 = np.abs(zb) ** 2
            sgn = rng.choice(np.array([-1.0, 1.0]), size=(1000, B))
            ps1 = np.abs((sgn @ mz) / n_r) ** 2
            p_fwer_a.append(float((1 + np.sum(np.max(ps1[:, :N_ON], axis=1) >= float(np.max(s1[:N_ON])))) / 1001.0))
            p_f0_a.append(float((1 + np.sum(ps1[:, F0_IDX] >= float(s1[F0_IDX]))) / 1001.0))
            vc = float(np.sum(np.abs(mz[:, F0_IDX]) ** 2)) / (n_r ** 2)
            snr_a.append(float(abs(zb[F0_IDX]) / np.sqrt(max(vc, 1e-18))))
        out["null_calibration_100reps"][f"D_min_{d_min}"] = {
            "n_total_sites": int(mb_all.size),
            "reject_rate_pFWER_le_005": round(float(np.mean(np.array(p_fwer_a) <= 0.05)), 4),
            "reject_rate_pf0_le_005": round(float(np.mean(np.array(p_f0_a) <= 0.05)), 4),
            "lambda_S1": round(float(np.median(np.array(snr_a) ** 2) / math.log(2.0)), 4),
        }
        print(f"  Null D_min={d_min:3d} bp | rej_FWER={out['null_calibration_100reps'][f'D_min_{d_min}']['reject_rate_pFWER_le_005']:.3f} lam={out['null_calibration_100reps'][f'D_min_{d_min}']['lambda_S1']:.3f}", flush=True)

    # 2. Dense Track 2 real arms at D_min in {200, 150, 100}
    target = set(DEV_CHROMS["human"])
    for arm_name, files, build, cmode in [
        ("PFV_Cellular_WT_hg38", sorted((T2_DIR / "gse97973").glob("GSM*_PFV_*_WT_*.bed.gz")), "hg38", "pfv_2bp"),
        ("MLV_K562_WT", [T2_DIR / "mlv_k562_LaFave_et_al.bed"], "hg19", "mlv_4bp"),
    ]:
        raw_by_c = {c: set() for c in target}
        for fp in files:
            op = gzip.open if fp.suffix == ".gz" else open
            with op(fp, "rt", encoding="ascii", errors="ignore") as fh:
                for line in fh:
                    if line.startswith(("track", "browser", "#")):
                        continue
                    p = line.rstrip("\n").split("\t")
                    if len(p) < 3:
                        continue
                    c = p[0]
                    if is_vault_final("human", c) or is_held_out("human", c) or c not in target:  # VERY FIRST GUARD
                        continue
                    s = int(p[1])
                    raw_by_c[c].add(s if cmode == "pfv_2bp" else (s + 1))
        by_c_38 = {c: [] for c in target}
        if build == "hg38":
            for c in target:
                if raw_by_c[c]:
                    by_c_38[c].append(np.array(sorted(raw_by_c[c]), dtype=np.int64))
        else:
            for c in sorted(target):
                arr = np.array(sorted(raw_by_c[c]), dtype=np.int64)
                if arr.size == 0:
                    continue
                ok, qci, qpos = fast_lo.lift_batch(c, arr)
                if np.any(ok):
                    for ti, tc in enumerate(fast_lo.chrom_list):
                        if not is_vault_final("human", tc):
                            m = qci[ok] == ti
                            if np.any(m):
                                by_c_38[tc].append(qpos[ok][m])

        valid_by_c = {}
        for c in sorted(target):
            if by_c_38[c]:
                arr = np.unique(np.concatenate(by_c_38[c]))
                arr = arr[(arr >= 80) & (arr < len(hg38_dev[c]) - 80)]
                valid_by_c[c] = arr[win_ok[c][arr] & win_ok[c][arr + 1]]
            else:
                valid_by_c[c] = np.empty(0, dtype=np.int64)

        out["dense_arms"][arm_name] = {}
        for d_min in (200, 150, 100):
            thinned = {c: greedy_thin_positions(valid_by_c[c], min_dist=d_min, seed=9200 + d_min) for c in sorted(target)}
            res = eval_ktwins_nested(
                hg38_dev, win_ok, thinned, mask_radius=12.0, is_half=True,
                k_values=(8,), max_events=None, seed=9300 + d_min, channels=("rank12",),
            )
            cd = _strip_spec(res)["by_K"]["8"]["channels"]["rank12"]
            out["dense_arms"][arm_name][f"D_min_{d_min}"] = {"n_events": res["n_events_matched"], **cd}
            print(f"  {arm_name:22s} D_min={d_min:3d} n={res['n_events_matched']:6d} | z={cd['snr_z_f0']:5.2f} Rnb={cd['R_nb']:5.2f}", flush=True)

    return out


def main() -> None:
    t0 = time.time()
    print("=== Step 5: Tool-Wide Power Design Probes (DEV ONLY) ===", flush=True)
    hg38_dev, _, win_ok = load_hg38_split_and_masks("DEV")
    fast_lo = FastChainLiftOverSplit(DATA_DIR / "ref" / "hg19ToHg38.over.chain.gz", split="DEV")
    t1_data = load_track1_somatic("DEV", hg38_dev, win_ok)
    cf_short, cf_mono = load_cfdna_ih02_split("DEV", hg38_dev, win_ok)
    g1k = load_1000g_germline_split("DEV", hg38_dev, win_ok)

    results = {
        "split": "DEV_ONLY",
        "probe_A_uncapping": probe_a_uncapping(hg38_dev, win_ok, t1_data, cf_short, cf_mono, fast_lo),
        "probe_B_band_and_ivw": probe_b_band_and_ivw(hg38_dev, win_ok, t1_data, cf_mono, g1k, fast_lo),
        "probe_C_tapers_and_envelope": probe_c_tapers_and_envelope(hg38_dev, win_ok, t1_data, cf_mono, g1k, fast_lo),
        "probe_D_hiv1_broadband": probe_d_hiv1_broadband(hg38_dev, win_ok, fast_lo),
        "probe_E_donor_weighting": probe_e_donor_weighting(hg38_dev, win_ok, t1_data),
        "probe_F_thinning_floor": probe_f_thinning_floor(hg38_dev, win_ok, fast_lo),
        "runtime_sec": round(time.time() - t0, 1),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON} in {results['runtime_sec']}s", flush=True)


if __name__ == "__main__":
    main()
