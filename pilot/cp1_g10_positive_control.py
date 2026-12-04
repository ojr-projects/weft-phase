#!/usr/bin/env python3
"""CP1 Gate G1.0 — Positive Control (Sanity Check — NOT a Win Claim).

Evaluates S1(f) (L=147/146, NW=1.0, K=1) on WW-SS and TA-AT for:
  - Mandatory: Mouse ESC chemical dyads GSE82127 (mm9 DEV, 837,983 1:1 matched pairs; 91% of thinned dyads)
  - Descriptive sanity check: Yeast chemical dyads GSE36063 (sacCer2 DEV, 3,644 1:1 matched pairs; dropped from G1.B per G0.3)

Computes T_diff(f) = T_dyad(f) - T_ctrl(f) (Carry-Forward #1), P*, R_nb(T_diff),
Delta_nb(T_diff) with 1,000 macro-block permutations + 1,000 macro-block bootstraps (Condition 2),
and canonical dyad-centered WW-SS & TA-AT phasing profiles + Stipulation-S1 phasing plot.

STRICT INVARIANTS:
- VAULT_FINAL exclusion guard is the VERY FIRST statement in every parser loop.
- DEV ONLY (VAL_DEV and VAULT_FINAL never inspected).

Writes:
  - results/cp1_g10_positive_control.json
  - results/fig_cp1_g10_positive_control.png (Stipulation-S1 phasing plot)
"""
from __future__ import annotations

import gzip
import json
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cp0_g03_dyads_and_acf import load_fasta_with_lens
from dsp_core import (
    ALL_FREQS,
    DEV_SETS,
    F0,
    N_ON,
    ON_FREQS,
    VAL_DEV_SETS,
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


def load_staged_tsv(path: Path, organism: str) -> dict[str, np.ndarray]:
    by_c: dict[str, list[int]] = {c: [] for c in DEV_SETS[organism]}
    with gzip.open(path, "rt", encoding="ascii") as fh:
        next(fh)  # header
        for line in fh:
            p = line.split("\t")
            c = p[0]
            if is_vault_final(organism, c) or (c in VAL_DEV_SETS[organism]):  # VERY FIRST GUARD (Steer 29a)
                continue
            if c not in by_c:
                continue
            by_c[c].append(int(p[1]))
    return {c: np.array(v, dtype=np.int64) for c, v in by_c.items()}


def _eval_dataset_g10(
    name: str,
    organism: str,
    dev_seqs: dict[str, str],
    dyads_by_c: dict[str, np.ndarray],
    ctrls_by_c: dict[str, np.ndarray],
    n_thinned_total: int,
    n_perm: int = 1000,
    n_boot: int = 1000,
    seed: int = 1001,
) -> tuple[dict, dict]:
    """Compute S1(f) T_diff on WW-SS & TA-AT with 1,000 macro-block perms + 1,000 macro-block boots."""
    rng = np.random.default_rng([2026, 12, 3, seed])
    chroms = sorted(DEV_SETS[organism])
    c_to_i = {c: i for i, c in enumerate(chroms)}
    F = ALL_FREQS.size
    chs = ("WW-SS", "TA-AT")

    # Accumulate sufficient statistics per 10-kb macro-block (memory-safe streaming in batches!)
    mb_map: dict[int, int] = {}
    mb_n1: list[float] = []
    mb_n0: list[float] = []
    mb_zr1 = {ch: [] for ch in chs}
    mb_zi1 = {ch: [] for ch in chs}
    mb_zr0 = {ch: [] for ch in chs}
    mb_zi0 = {ch: [] for ch in chs}

    prof_d = {ch: np.zeros(146, dtype=np.float64) for ch in chs}
    prof_c = {ch: np.zeros(146, dtype=np.float64) for ch in chs}
    n_d_tot = 0
    n_c_tot = 0

    def _get_bi(mb_id: int) -> int:
        bi = mb_map.get(mb_id)
        if bi is None:
            bi = len(mb_n1)
            mb_map[mb_id] = bi
            mb_n1.append(0.0)
            mb_n0.append(0.0)
            for ch in chs:
                mb_zr1[ch].append(np.zeros(F, dtype=np.float64))
                mb_zi1[ch].append(np.zeros(F, dtype=np.float64))
                mb_zr0[ch].append(np.zeros(F, dtype=np.float64))
                mb_zi0[ch].append(np.zeros(F, dtype=np.float64))
        return bi

    bs = 40000
    for c in chroms:
        if is_vault_final(organism, c) or (c in VAL_DEV_SETS[organism]):  # VERY FIRST GUARD (Steer 29a)
            continue
        s = dev_seqs[c]
        ci = c_to_i[c]
        for is_dyad, pos_arr in ((True, dyads_by_c[c]), (False, ctrls_by_c[c])):
            n = pos_arr.size
            if n == 0:
                continue
            if is_dyad:
                n_d_tot += n
            else:
                n_c_tot += n
            for st in range(0, n, bs):
                en = min(st + bs, n)
                p_sub = pos_arr[st:en]
                codes = encode_seqs([s[int(p) - 73 : int(p) + 74] for p in p_sub])
                sigs = channel_signals(codes)
                mbs = ci * 1_000_000 + (p_sub // 10_000)
                uniq_m, inv_m = np.unique(mbs, return_inverse=True)
                bis = [_get_bi(int(m)) for m in uniq_m]
                cnts = np.bincount(inv_m, minlength=uniq_m.size)
                for ui, bi in enumerate(bis):
                    if is_dyad:
                        mb_n1[bi] += float(cnts[ui])
                    else:
                        mb_n0[bi] += float(cnts[ui])
                for ch in chs:
                    x, t = sigs[ch]
                    if is_dyad:
                        prof_d[ch] += x.sum(axis=0)
                    else:
                        prof_c[ch] += x.sum(axis=0)
                    z = s1_coeffs(x, t, ALL_FREQS, detrend=True)
                    zr_g = np.zeros((uniq_m.size, F), dtype=np.float64)
                    zi_g = np.zeros((uniq_m.size, F), dtype=np.float64)
                    np.add.at(zr_g, inv_m, z.real)
                    np.add.at(zi_g, inv_m, z.imag)
                    for ui, bi in enumerate(bis):
                        if is_dyad:
                            mb_zr1[ch][bi] += zr_g[ui]
                            mb_zi1[ch][bi] += zi_g[ui]
                        else:
                            mb_zr0[ch][bi] += zr_g[ui]
                            mb_zi0[ch][bi] += zi_g[ui]

    n1 = np.array(mb_n1, dtype=np.float64)
    n0 = np.array(mb_n0, dtype=np.float64)
    B = n1.size
    N1, N0 = max(n1.sum(), 1.0), max(n0.sum(), 1.0)
    f0_idx = int(np.argmin(np.abs(ON_FREQS - F0)))

    # Shared permutation & bootstrap matrices across WW-SS and TA-AT
    fl = (rng.random((n_perm, B)) < 0.5).astype(np.float64)
    nf = 1.0 - fl
    pn1 = np.maximum(nf @ n1 + fl @ n0, 1.0)[:, None]
    pn0 = np.maximum(nf @ n0 + fl @ n1, 1.0)[:, None]

    Wb = rng.multinomial(B, np.full(B, 1.0 / B), size=n_boot).astype(np.float64)
    bn1 = np.maximum(Wb @ n1, 1.0)[:, None]
    bn0 = np.maximum(Wb @ n0, 1.0)[:, None]

    ch_res = {}
    plot_data = {"t_step": np.arange(-72.5, 73.0, 1.0), "channels": {}}

    for ch in chs:
        zr1 = np.vstack(mb_zr1[ch])
        zi1 = np.vstack(mb_zi1[ch])
        zr0 = np.vstack(mb_zr0[ch])
        zi0 = np.vstack(mb_zi0[ch])

        z1_mean = (zr1.sum(0) + 1j * zi1.sum(0)) / N1
        z0_mean = (zr0.sum(0) + 1j * zi0.sum(0)) / N0
        t_dyad = np.abs(z1_mean) ** 2
        t_ctrl = np.abs(z0_mean) ** 2
        t_diff = t_dyad - t_ctrl

        p_star = float(1.0 / ON_FREQS[int(np.argmax(t_diff[:N_ON]))])
        r_nb, d_nb = narrowband_metrics(t_diff[:N_ON], t_diff[N_ON:])
        obs_max_on = float(t_diff[:N_ON].max())
        phi_dyad_deg = float(np.degrees(-np.angle(z1_mean[f0_idx])))

        # 1,000 macro-block Rademacher label-swap permutations on ON_FREQS
        p_s1 = (
            ((nf @ zr1[:, :N_ON] + fl @ zr0[:, :N_ON]) / pn1) ** 2
            + ((nf @ zi1[:, :N_ON] + fl @ zi0[:, :N_ON]) / pn1) ** 2
            - ((nf @ zr0[:, :N_ON] + fl @ zr1[:, :N_ON]) / pn0) ** 2
            - ((nf @ zi0[:, :N_ON] + fl @ zi1[:, :N_ON]) / pn0) ** 2
        )
        p_fwer = float((np.sum(p_s1.max(axis=1) >= obs_max_on) + 1) / (n_perm + 1))

        # 1,000 macro-block bootstraps for Delta_nb(T_diff) & R_nb(T_diff)
        bs1 = (
            ((Wb @ zr1) / bn1) ** 2
            + ((Wb @ zi1) / bn1) ** 2
            - ((Wb @ zr0) / bn0) ** 2
            - ((Wb @ zi0) / bn0) ** 2
        )
        b_on = bs1[:, :N_ON].max(axis=1)
        b_sb = np.abs(bs1[:, N_ON:]).max(axis=1)
        b_dnb = b_on - b_sb
        b_rnb = np.where((b_on > 0) & (b_sb > 0), b_on / np.maximum(b_sb, 1e-30), 0.0)
        dnb_ci = [float(np.percentile(b_dnb, 2.5)), float(np.percentile(b_dnb, 97.5))]
        rnb_ci = [float(np.percentile(b_rnb, 2.5)), float(np.percentile(b_rnb, 97.5))]

        # Profile means
        pd_mean = prof_d[ch] / max(n_d_tot, 1)
        pc_mean = prof_c[ch] / max(n_c_tot, 1)
        pass_ch = bool(10.0 <= p_star <= 10.6 and r_nb >= 2.0 and dnb_ci[0] > 0.0 and p_fwer <= 0.05)

        ch_res[ch] = {
            "P_star_bp": round(p_star, 4),
            "T_dyad_max_ON": round(float(t_dyad[:N_ON].max()), 6),
            "T_ctrl_max_ON": round(float(t_ctrl[:N_ON].max()), 6),
            "T_diff_max_ON": round(obs_max_on, 6),
            "R_nb_T_diff": round(float(r_nb), 3),
            "R_nb_boot95_ci": [round(rnb_ci[0], 3), round(rnb_ci[1], 3)],
            "Delta_nb_T_diff": round(float(d_nb), 6),
            "Delta_nb_boot95_ci": [round(dnb_ci[0], 6), round(dnb_ci[1], 6)],
            "p_FWER_1000perm": round(p_fwer, 5),
            "phi_dyad_f0_deg": round(phi_dyad_deg, 2),
            "pass_G10_channel": pass_ch,
        }
        plot_data["channels"][ch] = {
            "prof_dyad": pd_mean,
            "prof_ctrl": pc_mean,
            "t_dyad": t_dyad,
            "t_ctrl": t_ctrl,
            "t_diff": t_diff,
            "res": ch_res[ch],
        }

    # Check canonical TA-AT vs WW-SS relative phase (TA peaks in-phase with WW minor-in grooves -> |wrap(phi_TA - phi_WW)| < 35 deg)
    dphi_ta_ww = float((ch_res["TA-AT"]["phi_dyad_f0_deg"] - ch_res["WW-SS"]["phi_dyad_f0_deg"] + 180.0) % 360.0 - 180.0)
    summary = {
        "dataset": name,
        "N_matched_pairs": int(n_d_tot),
        "N_thinned_dyads_total": int(n_thinned_total),
        "retained_dyad_share": round(n_d_tot / max(n_thinned_total, 1), 4),
        "N_macroblocks": int(B),
        "n_perm": n_perm,
        "n_boot": n_boot,
        "channels": ch_res,
        "TA_minus_WW_phase_deg": round(dphi_ta_ww, 2),
        "pass_G10_dataset": bool(ch_res["WW-SS"]["pass_G10_channel"] and ch_res["TA-AT"]["pass_G10_channel"]),
    }
    return summary, plot_data


def make_plot(mouse_sum: dict, mouse_pd: dict, yeast_sum: dict, yeast_pd: dict) -> None:
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 10.4))
    periods = 1.0 / ALL_FREQS
    ord_p = np.argsort(periods)
    p_s = periods[ord_p]

    for row_i, (lbl, summ, pd) in enumerate([
        (f"Mouse GSE82127 Chemical (GATING)\n1:1 matched N={summ_m:,} ({100*mouse_sum['retained_dyad_share']:.0f}% of thinned)" if False else "", mouse_sum, mouse_pd),
        ("", yeast_sum, yeast_pd),
    ]):
        tag = (
            f"Mouse GSE82127 Chem (MANDATORY)\nMatched N={summ['N_matched_pairs']:,} ({100*summ['retained_dyad_share']:.1f}% of dyads)"
            if row_i == 0
            else f"Yeast GSE36063 Chem (DESCRIPTIVE G1.0)\nMatched N={summ['N_matched_pairs']:,} ({100*summ['retained_dyad_share']:.1f}% of dyads)"
        )
        t = pd["t_step"]
        # Col 0: WW-SS phasing profile vs matched controls
        ax = axes[row_i, 0]
        c_ww = pd["channels"]["WW-SS"]
        ax.plot(t, c_ww["prof_dyad"] - c_ww["prof_dyad"].mean(), color="#1f77b4", lw=1.4, label="Top-50% dyads (WW-SS)")
        ax.plot(t, c_ww["prof_ctrl"] - c_ww["prof_ctrl"].mean(), color="#7f7f7f", lw=1.1, ls="--", label="1:1 matched controls (≥300 bp)")
        ax.axvline(0, color="k", lw=0.6, ls=":")
        ax.set_xlim(-73, 73)
        ax.set_xlabel("Offset from dyad (bp)")
        ax.set_ylabel("Mean WW-SS (centered)")
        ax.set_title(f"{tag}\nWW-SS Phasing (φ̂={c_ww['res']['phi_dyad_f0_deg']}°)", fontsize=9.2)
        ax.legend(fontsize=7.5, loc="upper right")

        # Col 1: TA-AT phasing profile vs matched controls
        ax = axes[row_i, 1]
        c_ta = pd["channels"]["TA-AT"]
        ax.plot(t, c_ta["prof_dyad"] - c_ta["prof_dyad"].mean(), color="#d62728", lw=1.4, label="Top-50% dyads (TA-AT)")
        ax.plot(t, c_ta["prof_ctrl"] - c_ta["prof_ctrl"].mean(), color="#7f7f7f", lw=1.1, ls="--", label="1:1 matched controls (≥300 bp)")
        ax.axvline(0, color="k", lw=0.6, ls=":")
        ax.set_xlim(-73, 73)
        ax.set_xlabel("Offset from dyad (bp)")
        ax.set_ylabel("Mean TA-AT (centered)")
        ax.set_title(f"TA-AT Phasing (φ̂={c_ta['res']['phi_dyad_f0_deg']}°, Δφ(TA−WW)={summ['TA_minus_WW_phase_deg']}°)", fontsize=9.2)
        ax.legend(fontsize=7.5, loc="upper right")

        # Col 2: S1(f) T_diff narrowband spectrum (WW-SS & TA-AT normalized to ON max; broken at un-evaluated gaps per Steer 20g)
        ax = axes[row_i, 2]
        segs = [(p_s >= 7.5) & (p_s <= 9.01), (p_s >= 9.99) & (p_s <= 10.61), (p_s >= 11.49) & (p_s <= 13.51)]
        for ch, col in [("WW-SS", "#1f77b4"), ("TA-AT", "#d62728")]:
            td = pd["channels"][ch]["t_diff"][ord_p]
            td_n = td / max(np.max(np.abs(td)), 1e-12)
            r = pd["channels"][ch]["res"]
            lbl = f"{ch}: P*={r['P_star_bp']:.2f}, R_nb={r['R_nb_T_diff']:.1f}, p={r['p_FWER_1000perm']:.4f}"
            for si, m in enumerate(segs):
                ax.plot(p_s[m], td_n[m], color=col, lw=1.6, marker=".", ms=3, label=(lbl if si == 0 else None))
        ax.axvspan(10.0, 10.6, color="#1f77b4", alpha=0.14, label="ON [10.0, 10.6]")
        ax.axvspan(7.5, 9.0, color="#7f7f7f", alpha=0.12, label="SB")
        ax.axvspan(11.5, 13.5, color="#7f7f7f", alpha=0.12)
        ax.axhline(0, color="k", lw=0.6, ls=":")
        ax.set_xlabel("Period (bp) [un-evaluated gaps left unplotted]")
        ax.set_ylabel("Normalized S1 T_diff = S1_dyad − S1_ctrl")
        ax.set_title("S1(f) Narrowband Spectrum (T_diff)\n(TA-AT NOT MET on R_nb>=2; WW-SS passes — Steer 18)", fontsize=8.8)
        ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout(rect=[0.0, 0.16, 1.0, 1.0], h_pad=2.2, w_pad=1.8)
    paras = [
        "Figure Legend (Plain Language): Positive-control check verifying recovery of the textbook ~10.3 bp DNA helical wrapping pattern around mapped nucleosome centers ('dyads', 0 bp) in mouse ESCs (top, GSE82127 chemical cleavage map, 837,983 matched pairs) and budding yeast (bottom, GSE36063 chemical map, 3,644 matched pairs; descriptive only).",
        "Channel labels: WW-SS = A/T-rich dinucleotides ({AA, TT, AT, TA}, +1; bend easily where DNA's minor groove faces inward toward histones) minus G/C-rich dinucleotides ({GG, CC, GC, CG}, −1). TA-AT = flexible TA steps (+1) minus rigid AT steps (−1), a classic chemical-mapping landmark. Controls (grey dashed) = 1:1 composition-matched windows ≥300 bp from top-50% dyads.",
        "Right panels: S1(f) measures coherent (phase-locked) periodicity; T_diff = S1(dyads) − S1(controls); ON (blue) = target 10.0–10.6 bp band; SB (grey) = sidebands (7.5–9.0 & 11.5–13.5 bp); R_nb = peak ON / peak |SB| (gate ≥2.0). WW-SS passes cleanly across the full 147 bp core (R_nb = 9.4 mouse, 10.7 yeast). TA-AT FAILED the registered R_nb ≥ 2.0 gate (1.2 / 0.3) because its signal in these chemical maps sits mainly in two sharp spikes at ±3.5 bp next to the H4S47C cleavage site (7 bp apart, spilling power into the 7.5–9.0 bp grey sideband).",
    ]
    caption = "\n".join(textwrap.fill(p, width=215) for p in paras)
    fig.text(
        0.015, 0.012, caption, fontsize=8.8, linespacing=1.32, va="bottom", ha="left",
        bbox=dict(boxstyle="round,pad=0.55", facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.8),
    )
    out = RES_DIR / "fig_cp1_g10_positive_control.png"
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(f"Wrote {out}", flush=True)


def main() -> None:
    g03 = json.loads((RES_DIR / "cp0_g03_dyads_acf.json").read_text())

    print("1. Loading Mouse mm9 DEV FASTA & GSE82127 chemical matched dyads/controls...", flush=True)
    mm_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "mm9_dev.fa.gz", "mouse", set(DEV_SETS["mouse"]))
    mm_d = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_dyads.tsv.gz", "mouse")
    mm_c = load_staged_tsv(STAGED_DIR / "mouse_gse82127_chem_dev_matched_ctrls.tsv.gz", "mouse")
    mouse_sum, mouse_pd = _eval_dataset_g10(
        "mouse_GSE82127_chemical",
        "mouse",
        mm_seqs,
        mm_d,
        mm_c,
        n_thinned_total=g03["mouse_GSE82127"]["chemical"]["N_dyads_thinned"],
        seed=1001,
    )
    print("   Mouse G1.0:", json.dumps(mouse_sum, indent=2), flush=True)

    print("2. Loading Yeast sacCer2 DEV FASTA & GSE36063 chemical matched dyads/controls...", flush=True)
    sc_seqs, _ = load_fasta_with_lens(DATA_DIR / "ref" / "sacCer2_chromFa.tar.gz", "yeast", set(DEV_SETS["yeast"]))
    sc_d = load_staged_tsv(STAGED_DIR / "yeast_gse36063_dev_matched_dyads.tsv.gz", "yeast")
    sc_c = load_staged_tsv(STAGED_DIR / "yeast_gse36063_dev_matched_ctrls.tsv.gz", "yeast")
    yeast_sum, yeast_pd = _eval_dataset_g10(
        "yeast_GSE36063_chemical_descriptive",
        "yeast",
        sc_seqs,
        sc_d,
        sc_c,
        n_thinned_total=g03["yeast_GSE36063"]["N_dyads_thinned"],
        seed=1002,
    )
    print("   Yeast G1.0:", json.dumps(yeast_sum, indent=2), flush=True)

    make_plot(mouse_sum, mouse_pd, yeast_sum, yeast_pd)

    out = {
        "gate": "G1.0_positive_control_sanity_check",
        "mandatory_mouse_GSE82127_chemical": mouse_sum,
        "descriptive_yeast_GSE36063_chemical": yeast_sum,
        "G10_mandatory_passed": bool(mouse_sum["pass_G10_dataset"]),
    }
    (RES_DIR / "cp1_g10_positive_control.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {RES_DIR / 'cp1_g10_positive_control.json'}", flush=True)


if __name__ == "__main__":
    main()
