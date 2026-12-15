"""Command-line interface for Corduroy (3-pillar Rust map-free nucleosome geometry toolkit).

Core subcommands:
  corduroy demo           Sub-second synthetic verification of Pillars 1 and 2
  corduroy bench          Runtime comparison of Rust corduroy vs. Python weft_phase
  corduroy scan           Pillar 1: Map-free rotational phasing (1:8 K-twins)
  corduroy translational  Pillar 2: Map-free Q1 continuous core-vs-flank scoring
  corduroy decompose      Pillar 3: Donor heterogeneity & 10-kb macro-block diagnostics
  corduroy overlay        Symmetry-audited physical dyad overlay (weft_phase A2)
  corduroy check-dyads    WW-SS palindrome symmetry audit (+/-1 bp offset detector)
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np

from corduroy import (
    TranslationalIndex,
    __version__,
    check_dyad_symmetry,
    expand_win147_to_win501,
    run_dyad_overlay,
    run_mapfree_scan,
)


def _write_json(payload: dict, path: str | None) -> None:
    if not path:
        return
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def _make_synthetic_dataset(length: int = 800_000, step: int = 280, seed: int = 42):
    rng = np.random.default_rng(seed)
    bases = np.array(list("ACGT"))
    arr = rng.choice(bases, size=length)
    evs = np.arange(400, length - 400, step, dtype=np.int64)
    for c in evs:
        for d in range(-70, 71):
            if abs(d) <= 5:
                continue
            ph = np.cos(2.0 * np.pi * d / 10.3)
            if ph > 0.3 and rng.random() < 0.7:
                arr[c + d] = "G" if rng.random() < 0.5 else "C"
            elif ph < -0.3 and rng.random() < 0.7:
                arr[c + d] = "A" if rng.random() < 0.5 else "T"
    seqs = {"chr1": "".join(arr.tolist())}
    win_ok = {"chr1": np.ones(length, dtype=bool)}
    events = {"chr1": evs}
    return seqs, win_ok, events


def _load_inputs(args: argparse.Namespace) -> tuple[dict[str, str], dict[str, np.ndarray]]:
    from weft_phase.io import build_valid_window_masks, load_fasta

    chroms = set(args.chroms.split(",")) if args.chroms else None
    seqs = load_fasta(args.fasta, chroms=chroms)
    win_ok = build_valid_window_masks(seqs, include_bed=args.include_mask, exclude_beds=args.exclude_mask)
    return seqs, win_ok


def cmd_demo(args: argparse.Namespace) -> None:
    """Run a sub-second synthetic verification across Pillars 1 (A1) and 2 (Q1)."""
    t0 = time.perf_counter()
    seqs, win_ok, events = _make_synthetic_dataset(length=1_000_000, step=450, seed=42)
    res_a1 = run_mapfree_scan(
        seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=200, n_boot=200, seed=42
    )
    win501 = {c: expand_win147_to_win501(m) for c, m in win_ok.items()}
    res_q1 = TranslationalIndex(seqs, win501).scan(events, mask_radius=6, n_perm=199, n_boot=100, seed=42)
    dt = time.perf_counter() - t0
    r12 = res_a1["A1"]["rank12"]
    q1c = res_q1["q1"]["p_coh_core_minus_flank"]
    print(f"Corduroy v{__version__} (Rust Core) Demo ({dt:.3f}s)")
    print(
        f"  [Pillar 1 A1] n_pairs={res_a1['A1']['n_a1_pairs']} K_eff={res_a1['A1']['K_eff_mean']} | "
        f"phi={r12['phi_pred_deg']:+.2f} deg R_nb={r12['R_nb']:.2f} "
        f"z={r12['snr_z_f0']:.2f} p_FWER={r12['p_FWER']:.4f} pass={r12['passes_joint_A1_gate']}"
    )
    print(
        f"  [Pillar 2 Q1] n_pairs={res_q1['n_matched_pairs']} | "
        f"p_coh_cmf={q1c['estimate']:+.5f} CI95={q1c['ci95']} P={q1c['p_two_sided']:.4f}"
    )
    _write_json({"A1": res_a1, "Q1": {"p_coh_core_minus_flank": q1c}}, getattr(args, "out_json", None))


def cmd_bench(args: argparse.Namespace) -> None:
    """Benchmark Rust Corduroy vs. Python weft_phase v1.1.0."""
    from weft_phase.analysis import run_mapfree_scan as py_run_mapfree_scan

    seqs, win_ok, events = _make_synthetic_dataset(length=args.length, step=args.step, seed=42)
    t0 = time.perf_counter()
    r_py = py_run_mapfree_scan(
        seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=args.n_perm, n_boot=args.n_boot, seed=42
    )
    t_py = time.perf_counter() - t0

    t0 = time.perf_counter()
    r_rs = run_mapfree_scan(
        seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=args.n_perm, n_boot=args.n_boot, seed=42
    )
    t_rs = time.perf_counter() - t0

    print(f"Benchmark ({args.length:,} bp, ~{events['chr1'].size:,} events, n_perm={args.n_perm}):")
    print(
        f"  Python weft_phase v1.1.0 : {t_py:.3f}s | z={r_py['A1']['rank12']['snr_z_f0']:.2f} "
        f"phi={r_py['A1']['rank12']['phi_pred_deg']:+.2f}"
    )
    print(
        f"  Rust   corduroy   v{__version__} : {t_rs:.3f}s | z={r_rs['A1']['rank12']['snr_z_f0']:.2f} "
        f"phi={r_rs['A1']['rank12']['phi_pred_deg']:+.2f}"
    )
    print(f"  Speedup                  : {t_py / max(t_rs, 1e-6):.2f}x")


def cmd_scan(args: argparse.Namespace) -> None:
    """Pillar 1: Run map-free rotational phasing scan with 1:K K-twins."""
    from weft_phase.io import load_events

    seqs, win_ok = _load_inputs(args)
    ev, grp_m, _ = load_events(
        args.events, set(seqs.keys()), fmt=args.format, center=args.center, group_col=args.group_col
    )
    nak = None
    if args.naked:
        nak, _, _ = load_events(args.naked, set(seqs.keys()), fmt=args.format, center=args.center)
    res = run_mapfree_scan(
        seqs, ev, win_ok,
        mask_radius=args.mask_radius, is_half=args.half_int, thin_bp=args.thin_bp,
        max_events=args.max_events if args.max_events > 0 else None,
        k_twins=args.k_twins, d_min=args.d_min, d_max=args.d_max,
        band_fallback=not args.no_band_fallback,
        groups_by_c=grp_m, naked_events_by_c=nak,
        n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
    )
    _write_json(res, args.out_json)
    a1 = res["A1"]
    if "rank12" in a1:
        r12 = a1["rank12"]
        print(
            f"[scan] n_pairs={a1['n_a1_pairs']} K_eff={a1['K_eff_mean']} "
            f"phi={r12['phi_pred_deg']:+.2f} R_nb={r12['R_nb']:.2f} z={r12['snr_z_f0']:.2f} p={r12['p_FWER']:.4f}"
        )
    else:
        print(f"[scan] n_pairs={a1.get('n_a1_pairs', 0)} warning={a1.get('warning', 'insufficient pairs')}")


def cmd_translational(args: argparse.Namespace) -> None:
    """Pillar 2: Run continuous Q1 translational core-minus-flank scoring (or paired contrast)."""
    from weft_phase.io import load_events

    seqs, win147 = _load_inputs(args)
    win501 = {c: expand_win147_to_win501(m) for c, m in win147.items()}
    ev_a, _, _ = load_events(args.events, set(seqs.keys()), fmt=args.format, center=args.center)
    idx = TranslationalIndex(seqs, win501)

    if args.compare:
        ev_b, _, _ = load_events(args.compare, set(seqs.keys()), fmt=args.format, center=args.center)
        res = idx.compare_pair(
            ev_a, ev_b,
            mask_radius=args.mask_radius, thin_bp=args.thin_bp,
            max_events=args.max_events if args.max_events > 0 else None,
            k_twins=args.k_twins, d_min=args.d_min, d_max=args.d_max,
            n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
        )
        if args.full_raw or "p_coh_cmf_diff" not in res:
            out_payload = res
        else:
            out_payload = {
                "n_matched_a": res["n_matched_a"],
                "n_matched_b": res["n_matched_b"],
                "p_coh_cmf_diff": res["p_coh_cmf_diff"],
            }
        if "p_coh_cmf_diff" in res:
            d = res["p_coh_cmf_diff"]
            print(
                f"[translational pair] n_a={res['n_matched_a']} n_b={res['n_matched_b']} "
                f"p_coh_cmf_diff={d['estimate']:+.5f} CI95={d['ci95']} P={d['p_two_sided']:.4f}"
            )
        else:
            print(f"[translational pair] warning={res.get('warning', 'insufficient pairs')}")
    else:
        res = idx.scan(
            ev_a,
            mask_radius=args.mask_radius, thin_bp=args.thin_bp,
            max_events=args.max_events if args.max_events > 0 else None,
            k_twins=args.k_twins, d_min=args.d_min, d_max=args.d_max,
            n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
        )
        if args.full_raw or "q1" not in res:
            out_payload = res
        else:
            out_payload = {
                "n_matched_pairs": res["n_matched_pairs"],
                "k_eff_mean": res["k_eff_mean"],
                "q1": {
                    "p_coh_core_minus_flank": res["q1"]["p_coh_core_minus_flank"],
                    "coh_on_minus_sb_core": res["q1"]["coh_on_minus_sb_core"],
                    "coh_vs_sb_ratio": res["q1"]["coh_vs_sb_ratio"],
                },
            }
        if "q1" in res:
            c = res["q1"]["p_coh_core_minus_flank"]
            s = res["q1"]["coh_on_minus_sb_core"]
            print(
                f"[translational] n_pairs={res['n_matched_pairs']} K_eff={res['k_eff_mean']:.2f} "
                f"p_coh_cmf={c['estimate']:+.5f} (P={c['p_two_sided']:.4f}) "
                f"on-sb={s['estimate']:+.5f} (P={s['p_two_sided']:.4f})"
            )
        else:
            print(f"[translational] n_pairs={res.get('n_matched_pairs', 0)} warning={res.get('warning', 'insufficient pairs')}")
    _write_json(out_payload, args.out_json)


def cmd_decompose(args: argparse.Namespace) -> None:
    """Pillar 3: Compute donor heterogeneity and 10-kb macro-block diagnostics."""
    from weft_phase.io import load_events

    seqs, win147 = _load_inputs(args)
    win501 = {c: expand_win147_to_win501(m) for c, m in win147.items()}
    ev, grp_m, _ = load_events(
        args.events, set(seqs.keys()), fmt=args.format, center=args.center, group_col=args.group_col
    )
    res = TranslationalIndex(seqs, win501).decompose(
        ev,
        groups_by_c=grp_m,
        mask_radius=args.mask_radius,
        thin_bp=args.thin_bp,
        max_events=args.max_events if args.max_events > 0 else None,
        k_twins=args.k_twins,
        d_min=args.d_min,
        d_max=args.d_max,
        n_perm=args.n_perm,
        donor_n_perm=args.donor_n_perm,
        include_macro_blocks=not args.no_macro_blocks,
        seed=args.seed,
    )
    if args.full_raw or "rot_a1" not in res:
        out_payload = res
    else:
        out_payload = {
            "n_matched_pairs": res["n_matched_pairs"],
            "n_blocks": res["n_blocks"],
            "k_eff_mean": res["k_eff_mean"],
            "rot_a1": {
                "pooled_mean": res["rot_a1"]["pooled_mean"],
                "pooled_se": res["rot_a1"]["pooled_se"],
                "pooled_z": res["rot_a1"]["pooled_z"],
            },
            "donor_summary": res["donor_summary"],
            "macro_blocks": res["macro_blocks"],
        }
    _write_json(out_payload, args.out_json)
    ds = res.get("donor_summary")
    donor_msg = (
        f"donors={ds['n_donors']} I2={ds['i2_pct']:.1f}% p_het={ds['p_donor_het']:.4f}"
        if ds is not None
        else "donors=none"
    )
    print(
        f"[decompose] n_pairs={res['n_matched_pairs']} blocks={len(res.get('macro_blocks', []))} {donor_msg}"
    )


def cmd_overlay(args: argparse.Namespace) -> None:
    """Run symmetry-audited physical dyad overlay (weft_phase A2)."""
    from weft_phase.io import load_events

    seqs, win_ok = _load_inputs(args)
    dy, _, _ = load_events(args.dyads, set(seqs.keys()), fmt="auto", center="start")
    if args.dyad_shift != 0:
        dy = {c: (arr + int(args.dyad_shift)) for c, arr in dy.items()}
    ev, _, _ = load_events(args.events, set(seqs.keys()), fmt=args.format, center=args.center)
    nak = None
    if args.naked:
        nak, _, _ = load_events(args.naked, set(seqs.keys()), fmt=args.format, center=args.center)
    res = run_dyad_overlay(
        seqs, dy, ev, win_ok,
        k_mer=args.kmer, is_half=args.half_int, thin_bp=args.thin_bp,
        naked_events_by_c=nak, n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
    )
    _write_json(res, args.out_json)
    a2 = res["A2"]
    print(f"[overlay] n_in_win={a2['n_in_window']} phi={a2['phi_rate_deg']:+.2f} R_nb={a2['R_nb']:.2f}")


def cmd_check_dyads(args: argparse.Namespace) -> None:
    """Audit WW-SS palindrome symmetry across shifts (-2..+2 bp) to catch +/-1 bp offsets."""
    from weft_phase.io import load_events, load_fasta

    chroms = set(args.chroms.split(",")) if args.chroms else None
    seqs = load_fasta(args.fasta, chroms=chroms)
    dy, _, _ = load_events(args.dyads, set(seqs.keys()), fmt="auto", center="start")
    res = check_dyad_symmetry(seqs, dy, max_dyads=args.max_dyads, seed=args.seed)
    _write_json(res, args.out_json)
    print(
        f"[check-dyads] recommended_shift={res['recommended_shift_bp']:+d} bp "
        f"WW-SS phi={res['recommended_ww_ss_phi_deg']:+.2f} deg r={res['recommended_palindrome_corr']:+.4f}"
    )


def _add_common_event_args(p: argparse.ArgumentParser) -> None:
    p.add_argument("--fasta", required=True)
    p.add_argument("--events", required=True)
    p.add_argument("--format", default="auto", choices=["auto", "bed", "vcf", "tsv"])
    p.add_argument("--center", default="start", choices=["start", "mid", "5p"])
    p.add_argument("--chroms", default=None)
    p.add_argument("--include-mask", default=None)
    p.add_argument("--exclude-mask", action="append", default=None)
    p.add_argument("--thin-bp", type=int, default=200)
    p.add_argument("--max-events", type=int, default=0)
    p.add_argument("--k-twins", type=int, default=8)
    p.add_argument("--n-perm", type=int, default=999)
    p.add_argument("--n-boot", type=int, default=200)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--out-json", default=None)


def build_parser() -> argparse.ArgumentParser:
    """Build argument parser for the Corduroy three-pillar CLI."""
    ap = argparse.ArgumentParser(prog="corduroy", description="Corduroy Rust-accelerated map-free nucleosome geometry CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_demo = sub.add_parser("demo", help="Run sub-second Rust Core verification (Pillars 1 and 2)")
    p_demo.add_argument("--out-json", default=None)
    p_demo.set_defaults(func=cmd_demo)

    p_bench = sub.add_parser("bench", help="Benchmark Rust Corduroy vs. Python weft_phase v1.1.0")
    p_bench.add_argument("--length", type=int, default=2_000_000)
    p_bench.add_argument("--step", type=int, default=250)
    p_bench.add_argument("--n-perm", type=int, default=500)
    p_bench.add_argument("--n-boot", type=int, default=500)
    p_bench.set_defaults(func=cmd_bench)

    p_scan = sub.add_parser("scan", help="Pillar 1: Map-free rotational phasing scan")
    _add_common_event_args(p_scan)
    p_scan.add_argument("--group-col", type=int, default=None)
    p_scan.add_argument("--naked", default=None)
    p_scan.add_argument("--mask-radius", type=int, default=5, choices=[5, 6, 10, 12, 15])
    p_scan.add_argument("--half-int", action="store_true")
    p_scan.add_argument("--d-min", type=int, default=200)
    p_scan.add_argument("--d-max", type=int, default=500)
    p_scan.add_argument("--no-band-fallback", action="store_true")
    p_scan.set_defaults(func=cmd_scan)

    p_tr = sub.add_parser("translational", help="Pillar 2: Continuous Q1 core-vs-flank scoring")
    _add_common_event_args(p_tr)
    p_tr.add_argument("--compare", default=None, help="Optional second event file (Arm B) for block-paired contrast")
    p_tr.add_argument("--mask-radius", type=int, default=6)
    p_tr.add_argument("--d-min", type=int, default=600)
    p_tr.add_argument("--d-max", type=int, default=2000)
    p_tr.add_argument("--full-raw", action="store_true", help="Include raw experimental Q2/Q4 fields in JSON output")
    p_tr.set_defaults(func=cmd_translational)

    p_dec = sub.add_parser("decompose", help="Pillar 3: Donor heterogeneity and 10-kb macro-block diagnostics")
    _add_common_event_args(p_dec)
    p_dec.add_argument("--group-col", type=int, default=None)
    p_dec.add_argument("--mask-radius", type=int, default=6)
    p_dec.add_argument("--d-min", type=int, default=600)
    p_dec.add_argument("--d-max", type=int, default=2000)
    p_dec.add_argument("--donor-n-perm", type=int, default=999)
    p_dec.add_argument("--no-macro-blocks", action="store_true")
    p_dec.add_argument("--full-raw", action="store_true", help="Include raw experimental diagnostics in JSON output")
    p_dec.set_defaults(func=cmd_decompose)

    p_ov = sub.add_parser("overlay", help="Expectation-normalized physical dyad overlay (weft_phase A2)")
    _add_common_event_args(p_ov)
    p_ov.add_argument("--dyads", required=True)
    p_ov.add_argument("--dyad-shift", type=int, default=0)
    p_ov.add_argument("--kmer", type=int, default=3, choices=[3, 4])
    p_ov.add_argument("--half-int", action="store_true")
    p_ov.add_argument("--naked", default=None)
    p_ov.set_defaults(func=cmd_overlay)

    p_cd = sub.add_parser("check-dyads", help="WW-SS palindrome symmetry audit for dyad maps")
    p_cd.add_argument("--fasta", required=True)
    p_cd.add_argument("--dyads", required=True)
    p_cd.add_argument("--chroms", default=None)
    p_cd.add_argument("--max-dyads", type=int, default=200_000)
    p_cd.add_argument("--seed", type=int, default=42)
    p_cd.add_argument("--out-json", default=None)
    p_cd.set_defaults(func=cmd_check_dyads)

    return ap


def main(argv: list[str] | None = None) -> None:
    """CLI entrypoint for Corduroy."""
    ap = build_parser()
    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
