"""Command-Line Interface for WEFT-Phase (`weft-phase`).

Subcommands:
  weft-phase demo         Zero-download <3s verification & tutorial run
  weft-phase scan         Map-free A1 rotational phasing on any BED/VCF/TSV + FASTA
  weft-phase overlay      Expectation-normalized A2 physical dyad overlay (+ optional --naked)
  weft-phase check-dyads  WW-SS dyad symmetry audit (catches silent +/-1 bp export shifts)
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

from weft_phase import __version__
from weft_phase.analysis import (
    check_dyad_symmetry,
    run_demo,
    run_dyad_overlay,
    run_mapfree_scan,
)
from weft_phase.io import build_valid_window_masks, load_events, load_fasta


def _write_json(obj: dict, path: str | None) -> None:
    if path:
        p = Path(path)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")
        print(f"Wrote JSON -> {p}", flush=True)


def _cmd_demo(args: argparse.Namespace) -> int:
    t0 = time.time()
    print(f"WEFT-Phase v{__version__} — Running zero-download synthetic verification demo...", flush=True)
    res = run_demo(seed=args.seed)
    sym = res["check_dyads"]
    print(f"  [check-dyads] recommended_shift={sym['recommended_shift_bp']:+d} bp | WW-SS φ={sym['recommended_ww_ss_phi_deg']:+.2f}° | palindrome r={sym['recommended_palindrome_corr']:.4f}")
    for key, lbl in [("OUT_0deg", "Planted OUT (0°)"), ("IN_180deg", "Planted IN (180°)"), ("Null_Control", "Random Null")]:
        mc = res[key]["A1"]["rank12"]
        a2 = res[key]["A2"]
        print(
            f"  [{lbl:18s}] A1(map-free): φ={mc['phi_pred_deg']:+6.1f}° (CI {mc['phi_ci95_deg']}, w={mc['phi_ci95_width_deg']:.1f}°) R_nb={mc['R_nb']:5.1f} p {mc['p_FWER_str']} gate={'PASS' if mc['passes_joint_A1_gate'] else 'FAIL'} | "
            f"A2(dyad): φ={a2['phi_rate_deg']:+6.1f}° R_nb={a2['R_nb']:5.1f} p {a2['p_FWER_str']} gate={'PASS' if a2['passes_A2_gate'] else 'FAIL'}"
        )
    _write_json(res, args.out)
    if args.plot:
        from weft_phase.plotting import plot_demo_result
        p = plot_demo_result(res, args.plot)
        print(f"Wrote plot -> {p}", flush=True)
    print(f"Demo finished cleanly in {time.time() - t0:.2f}s.", flush=True)
    return 0


def _cmd_scan(args: argparse.Namespace) -> int:
    t0 = time.time()
    chrom_filt = set(args.chroms.split(",")) if args.chroms else None
    print(f"WEFT-Phase v{__version__} — Map-Free A1 Rotational Phasing Scan (M={args.mask_radius} bp)...", flush=True)
    seqs = load_fasta(args.fasta, chroms=chrom_filt)
    win_ok = build_valid_window_masks(seqs, include_bed=args.include_mask, exclude_beds=args.exclude_mask)
    ev, gr, qc_in = load_events(args.events, set(seqs.keys()), fmt=args.format, center=args.center, group_col=args.group_col)
    ctrl = None
    if args.controls:
        ctrl, _, _ = load_events(args.controls, set(seqs.keys()), fmt="auto", center=args.center)
    nak = None
    if args.naked:
        nak, _, _ = load_events(args.naked, set(seqs.keys()), fmt=args.format, center=args.center)

    max_ev = args.max_events if (args.max_events is not None and args.max_events > 0) else None
    res = run_mapfree_scan(
        seqs=seqs, events_by_c=ev, win_ok=win_ok, mask_radius=args.mask_radius, is_half=args.half_int,
        thin_bp=args.thin_bp, max_events=max_ev, k_twins=args.k_twins, d_min=args.d_min, d_max=args.d_max,
        band_fallback=(not args.no_band_fallback), groups_by_c=gr, controls_by_c=ctrl,
        naked_events_by_c=nak, n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
    )
    res["input_file"] = str(args.events)
    res["input_qc"] = qc_in
    a1 = res["A1"]
    ctrl_info = ""
    if a1.get("control_band_bp"):
        fb = " fallback" if a1.get("band_fallback_triggered") else ""
        ctrl_info = f" | 1:{a1['k_twins_requested']} K_eff={a1['K_eff_mean']:.2f} {a1['control_band_bp']} bp{fb}"
    print(f"  Events: raw={qc_in['n_raw_records']:,} -> valid_147bp={res['event_qc']['n_valid_whole147bp']:,} -> thinned={res['event_qc']['n_thinned']:,} -> A1 pairs={a1['n_a1_pairs']:,} ({a1['n_clusters']:,} {a1.get('cluster_unit', '')}{ctrl_info})")
    if "rank12" in a1:
        for ch in ("rank12", "WW-SS"):
            m = a1[ch]
            print(
                f"  [A1 {ch:6s}] {m['orientation']:26s} | φ={m['phi_pred_deg']:+6.2f}° (95% CI {m['phi_ci95_deg']}, width={m['phi_ci95_width_deg']:.1f}°) | "
                f"R_nb={m['R_nb']:5.2f} | z={m['snr_z_f0']:5.2f} | P*={m['P_star_bp']:.2f} bp | p_FWER {m['p_FWER_str']} | gate={'PASS' if m['passes_joint_A1_gate'] else 'FAIL'}"
            )
    if "paired_cell_vs_naked_A1" in res and "p_swap_str" in res["paired_cell_vs_naked_A1"]:
        pr = res["paired_cell_vs_naked_A1"]
        print(f"  [PAIRED CELL vs NAKED A1] amp_diff={pr['amp_diff_cell_minus_naked']:+.5f} (95% CI {pr['amp_diff_boot95_ci']}), p_swap {pr['p_swap_str']}")
    _write_json(res, args.out)
    if args.plot and "rank12" in a1:
        from weft_phase.plotting import plot_scan_result
        p = plot_scan_result(res, args.plot)
        print(f"Wrote plot -> {p}", flush=True)
    print(f"Done in {time.time() - t0:.1f}s.", flush=True)
    return 0


def _cmd_overlay(args: argparse.Namespace) -> int:
    t0 = time.time()
    chrom_filt = set(args.chroms.split(",")) if args.chroms else None
    print(f"WEFT-Phase v{__version__} — Expectation-Normalized A2 Physical Dyad Overlay ({args.kmer}-mer)...", flush=True)
    seqs = load_fasta(args.fasta, chroms=chrom_filt)
    win_ok = build_valid_window_masks(seqs, include_bed=args.include_mask, exclude_beds=args.exclude_mask)
    dy, _, _ = load_events(args.dyads, set(seqs.keys()), fmt="auto", center="start")
    if args.dyad_shift != 0:
        dy = {c: (arr + int(args.dyad_shift)) for c, arr in dy.items()}
    ev, _, qc_in = load_events(args.events, set(seqs.keys()), fmt=args.format, center=args.center)
    nak = None
    if args.naked:
        nak, _, _ = load_events(args.naked, set(seqs.keys()), fmt=args.format, center=args.center)

    res = run_dyad_overlay(
        seqs=seqs, dyads_by_c=dy, events_by_c=ev, win_ok=win_ok, k_mer=args.kmer, is_half=args.half_int,
        thin_bp=args.thin_bp, axis_deg=args.axis_deg, naked_events_by_c=nak, n_perm=args.n_perm,
        n_boot=args.n_boot, seed=args.seed,
    )
    res["input_file"] = str(args.events)
    res["input_qc"] = qc_in
    if res["dyad_qc"]["symmetry_warning"]:
        print(f"  WARNING: {res['dyad_qc']['symmetry_warning']}", file=sys.stderr)
    a2 = res["A2"]
    print(f"  Dyads={res['dyad_qc']['n_dyads_valid_whole147bp']:,} (WW-SS φ={res['dyad_qc']['ww_ss_phi_deg']:+.2f}°) | Events in +/-73bp window={a2['n_in_window']:,}")
    if "R_nb" in a2:
        print(
            f"  [A2] {a2['orientation']:26s} | φ={a2['phi_rate_deg']:+6.2f}° (95% CI {a2['phi_ci95_deg']}, width={a2['phi_ci95_width_deg']:.1f}°) | "
            f"amp_f0={a2['amp_f0']:.4f} | R_nb={a2['R_nb']:5.2f} | Δ_nb lo95={a2['Delta_nb_boot95_ci'][0]:+.5f} | p_FWER {a2['p_FWER_str']} | SHL±3.5={a2['shl35_docking']['excess_over_local_flank']:+.3f} | gate={'PASS' if a2['passes_A2_gate'] else 'FAIL'}"
        )
        print(f"  Scope: {res['claim_scope']}")
    if "naked_A2" in res and "R_nb" in res["naked_A2"]:
        na2 = res["naked_A2"]
        print(f"  [NAKED A2] φ={na2['phi_rate_deg']:+.2f}° | amp_f0={na2['amp_f0']:.4f} | R_nb={na2['R_nb']:.2f} | p_FWER {na2['p_FWER_str']}")
    if "paired_cell_vs_naked_A2" in res and "p_swap_str" in res["paired_cell_vs_naked_A2"]:
        pr = res["paired_cell_vs_naked_A2"]
        print(f"  [PAIRED CELL vs NAKED A2] A_rot_diff={pr['A_rot_diff_cell_minus_naked']:+.4f} (CI {pr['A_rot_diff_boot95_ci']}), p_swap {pr['p_swap_str']} | SHL±3.5 diff={pr['SHL35_diff_cell_minus_naked']:+.3f} (CI {pr['SHL35_diff_boot95_ci']})")
    _write_json(res, args.out)
    if args.plot and "R_nb" in a2:
        from weft_phase.plotting import plot_overlay_result
        p = plot_overlay_result(res, args.plot)
        print(f"Wrote plot -> {p}", flush=True)
    print(f"Done in {time.time() - t0:.1f}s.", flush=True)
    return 0


def _cmd_check_dyads(args: argparse.Namespace) -> int:
    chrom_filt = set(args.chroms.split(",")) if args.chroms else None
    seqs = load_fasta(args.fasta, chroms=chrom_filt)
    dy, _, _ = load_events(args.dyads, set(seqs.keys()), fmt="auto", center="start")
    res = check_dyad_symmetry(seqs, dy, max_dyads=args.max_dyads, seed=args.seed)
    print(f"WEFT-Phase v{__version__} — Dyad WW-SS Symmetry Audit (N={res['n_dyads_total']:,}):")
    for k, v in res["shifts"].items():
        mark = "  <-- RECOMMENDED" if v["shift_bp"] == res["recommended_shift_bp"] else ""
        print(f"  shift={v['shift_bp']:+d} bp | WW-SS φ={v['ww_ss_phi_deg']:+7.2f}° (|Δ180°|={v['dist_from_180_deg']:5.2f}°) | palindrome r={v['palindrome_corr']:+.5f}{mark}")
    _write_json(res, args.out)
    return 0


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="weft-phase",
        description="WEFT-Phase: Map-Free Nucleosome Rotational Phasing & Dyad Overlay Toolkit.",
    )
    ap.add_argument("--version", action="version", version=f"weft-phase {__version__}")
    sub = ap.add_subparsers(dest="command", required=True)

    p_demo = sub.add_parser("demo", help="Run a zero-download <3s synthetic verification demo")
    p_demo.add_argument("--out", type=str, default=None, help="Optional JSON output path")
    p_demo.add_argument("--plot", type=str, default=None, help="Optional PNG figure output path")
    p_demo.add_argument("--seed", type=int, default=2026)
    p_demo.set_defaults(func=_cmd_demo)

    def _add_common_io(p: argparse.ArgumentParser) -> None:
        p.add_argument("--events", required=True, help="Input point events (BED, VCF, or TSV; plain or .gz)")
        p.add_argument("--fasta", required=True, help="Reference genome FASTA (plain or .fa.gz)")
        p.add_argument("--format", choices=["auto", "bed", "vcf", "tsv"], default="auto")
        p.add_argument("--center", choices=["start", "mid", "5p"], default="start", help="BED coordinate mode (default: start)")
        p.add_argument("--chroms", type=str, default=None, help="Optional comma-separated chromosome filter (e.g. chr22)")
        p.add_argument("--include-mask", type=str, default=None, help="Optional unique-mappability BED to include")
        p.add_argument("--exclude-mask", action="append", default=None, help="Optional repeat/TRF BED to exclude (repeatable)")
        p.add_argument("--half-int", action="store_true", help="Use half-integer (pos + 0.5) centers for even-bp TSDs / dinucleotides")
        p.add_argument("--thin-bp", type=int, default=200, help="Minimum greedy thinning spacing in bp (default: 200)")
        p.add_argument("--naked", type=str, default=None, help="Optional paired in vitro naked-DNA control events file")
        p.add_argument("--n-perm", type=int, default=1000, help="Number of permutations (default: 1000)")
        p.add_argument("--n-boot", type=int, default=1000, help="Number of cluster bootstraps (default: 1000)")
        p.add_argument("--seed", type=int, default=42)
        p.add_argument("--out", type=str, default=None, help="Output JSON path")
        p.add_argument("--plot", type=str, default=None, help="Optional output PNG plot path")

    p_scan = sub.add_parser("scan", help="Map-free A1 rotational phasing scan (zero nucleosome map needed)")
    _add_common_io(p_scan)
    p_scan.add_argument("--mask-radius", type=int, choices=[5, 6, 10, 12, 15], default=5, help="Central motif exclusion radius M in bp (default: 5)")
    p_scan.add_argument("--k-twins", type=int, default=8, help="Matched local 3-mer/2-mer control twins per event (default: 8)")
    p_scan.add_argument("--d-min", type=int, default=200, help="Inner local control annulus radius in bp (default: 200)")
    p_scan.add_argument("--d-max", type=int, default=500, help="Outer local control annulus radius in bp (default: 500)")
    p_scan.add_argument("--no-band-fallback", action="store_true", help="Disable automatic [d_min, 1500] bp fallback when K_eff < 4.0")
    p_scan.add_argument("--max-events", type=int, default=0, help="Optional maximum thinned events for A1 scan (0 = uncapped, default: 0)")
    p_scan.add_argument("--controls", type=str, default=None, help="Optional user-supplied matched control coordinates")
    p_scan.add_argument("--group-col", type=int, default=None, help="Optional 0-based column index for donor/sample clustering")
    p_scan.set_defaults(func=_cmd_scan)

    p_ov = sub.add_parser("overlay", help="Expectation-normalized A2 physical dyad overlay")
    _add_common_io(p_ov)
    p_ov.add_argument("--dyads", required=True, help="Dyad coordinate file (BED or TSV chrom\\tpos; plain or .gz)")
    p_ov.add_argument("--dyad-shift", type=int, default=0, help="Optional integer bp shift to apply to dyads (e.g. -1 if recommended by check-dyads)")
    p_ov.add_argument("--kmer", type=int, choices=[3, 4], default=3, help="Context normalization order (3 or 4, default: 3)")
    p_ov.add_argument("--axis-deg", type=float, default=None, help="Optional reference phase axis in degrees (e.g. 0 or 180) for A_rot")
    p_ov.set_defaults(func=_cmd_overlay)

    p_cd = sub.add_parser("check-dyads", help="Audit WW-SS dyad symmetry to catch +/-1 bp coordinate shifts")
    p_cd.add_argument("--dyads", required=True, help="Dyad coordinate file (BED or TSV; plain or .gz)")
    p_cd.add_argument("--fasta", required=True, help="Reference genome FASTA (plain or .fa.gz)")
    p_cd.add_argument("--chroms", type=str, default=None, help="Optional comma-separated chromosome filter")
    p_cd.add_argument("--max-dyads", type=int, default=200_000)
    p_cd.add_argument("--seed", type=int, default=42)
    p_cd.add_argument("--out", type=str, default=None, help="Optional JSON output path")
    p_cd.set_defaults(func=_cmd_check_dyads)

    return ap


def main(argv: list[str] | None = None) -> int:
    ap = build_parser()
    args = ap.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
