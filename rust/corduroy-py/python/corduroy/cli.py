"""Command-line interface for Corduroy (Rust-accelerated map-free nucleosome phasing)."""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
import numpy as np

from corduroy import __version__, run_mapfree_scan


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
            # SS (G/C) peaking at d=0 corresponds to Minor-Groove-OUT (~0 deg)
            if ph > 0.3 and rng.random() < 0.7:
                arr[c + d] = "G" if rng.random() < 0.5 else "C"
            elif ph < -0.3 and rng.random() < 0.7:
                arr[c + d] = "A" if rng.random() < 0.5 else "T"
    seqs = {"chr1": "".join(arr.tolist())}
    win_ok = {"chr1": np.ones(length, dtype=bool)}
    events = {"chr1": evs}
    return seqs, win_ok, events


def cmd_demo(args: argparse.Namespace) -> None:
    t0 = time.perf_counter()
    seqs, win_ok, events = _make_synthetic_dataset(length=500_000, step=350, seed=42)
    res = run_mapfree_scan(
        seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=200, n_boot=200, seed=42
    )
    dt = time.perf_counter() - t0
    r12 = res["A1"]["rank12"]
    print(f"Corduroy v{__version__} (Rust Core) Demo ({dt:.3f}s)")
    print(
        f"  n_pairs={res['A1']['n_a1_pairs']} K_eff={res['A1']['K_eff_mean']} | "
        f"phi={r12['phi_pred_deg']:+.2f} deg R_nb={r12['R_nb']:.2f} "
        f"z={r12['snr_z_f0']:.2f} p_FWER={r12['p_FWER']:.4f} pass={r12['passes_joint_A1_gate']}"
    )


def cmd_bench(args: argparse.Namespace) -> None:
    from weft_phase.analysis import run_mapfree_scan as py_run_mapfree_scan

    seqs, win_ok, events = _make_synthetic_dataset(length=args.length, step=args.step, seed=42)
    t0 = time.perf_counter()
    r_py = py_run_mapfree_scan(seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=args.n_perm, n_boot=args.n_boot, seed=42)
    t_py = time.perf_counter() - t0

    t0 = time.perf_counter()
    r_rs = run_mapfree_scan(seqs, events, win_ok, mask_radius=5, k_twins=8, n_perm=args.n_perm, n_boot=args.n_boot, seed=42)
    t_rs = time.perf_counter() - t0

    print(f"Benchmark ({args.length:,} bp, ~{events['chr1'].size:,} events, n_perm={args.n_perm}):")
    print(f"  Python weft_phase v1.1.0 : {t_py:.3f}s | z={r_py['A1']['rank12']['snr_z_f0']:.2f} phi={r_py['A1']['rank12']['phi_pred_deg']:+.2f}")
    print(f"  Rust   corduroy   v{__version__} : {t_rs:.3f}s | z={r_rs['A1']['rank12']['snr_z_f0']:.2f} phi={r_rs['A1']['rank12']['phi_pred_deg']:+.2f}")
    print(f"  Speedup                  : {t_py / max(t_rs, 1e-6):.2f}x")


def cmd_scan(args: argparse.Namespace) -> None:
    from weft_phase.io import build_whole_147_mask, load_events, load_fasta, match_events_to_genome

    seqs = load_fasta(args.fasta, chrom_filter=None)
    win_ok = build_whole_147_mask(seqs, umap_bed=args.umap, rmsk_file=args.rmsk, trf_file=args.trf)
    raw_ev, grp = load_events(args.events, center=args.center, chrom_col=args.chrom_col, pos_col=args.pos_col, group_col=args.group_col)
    ev, grp_m = match_events_to_genome(raw_ev, seqs, groups_by_c=grp)
    nak = None
    if args.naked:
        raw_nak, _ = load_events(args.naked, center=args.center, chrom_col=args.chrom_col, pos_col=args.pos_col)
        nak, _ = match_events_to_genome(raw_nak, seqs)
    res = run_mapfree_scan(
        seqs, ev, win_ok,
        mask_radius=args.mask_radius, is_half=args.half_int, thin_bp=args.thin_bp,
        max_events=args.max_events if args.max_events > 0 else None,
        k_twins=args.k_twins, d_min=args.d_min, d_max=args.d_max,
        band_fallback=not args.no_band_fallback,
        groups_by_c=grp_m, naked_events_by_c=nak,
        n_perm=args.n_perm, n_boot=args.n_boot, seed=args.seed,
    )
    if args.out_json:
        Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
        Path(args.out_json).write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    r12 = res["A1"]["rank12"]
    print(f"n_pairs={res['A1']['n_a1_pairs']} K_eff={res['A1']['K_eff_mean']} phi={r12['phi_pred_deg']:+.2f} R_nb={r12['R_nb']:.2f} z={r12['snr_z_f0']:.2f} p={r12['p_FWER']:.4f}")


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="corduroy", description="Corduroy Rust-accelerated map-free nucleosome phasing CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_demo = sub.add_parser("demo", help="Run sub-second Rust Core synthetic verification")
    p_demo.set_defaults(func=cmd_demo)

    p_bench = sub.add_parser("bench", help="Benchmark Rust Corduroy vs Python weft_phase v1.1.0")
    p_bench.add_argument("--length", type=int, default=2_000_000)
    p_bench.add_argument("--step", type=int, default=250)
    p_bench.add_argument("--n-perm", type=int, default=500)
    p_bench.add_argument("--n-boot", type=int, default=500)
    p_bench.set_defaults(func=cmd_bench)

    p_scan = sub.add_parser("scan", help="Run map-free rotational phasing scan")
    p_scan.add_argument("--fasta", required=True)
    p_scan.add_argument("--events", required=True)
    p_scan.add_argument("--center", default="pos0", choices=["pos0", "pos1", "start", "mid", "end"])
    p_scan.add_argument("--chrom-col", default="0")
    p_scan.add_argument("--pos-col", default="1")
    p_scan.add_argument("--group-col", default=None)
    p_scan.add_argument("--umap", default=None)
    p_scan.add_argument("--rmsk", default=None)
    p_scan.add_argument("--trf", default=None)
    p_scan.add_argument("--naked", default=None)
    p_scan.add_argument("--mask-radius", type=int, default=5, choices=[5, 6, 10, 12, 15])
    p_scan.add_argument("--half-int", action="store_true")
    p_scan.add_argument("--thin-bp", type=int, default=200)
    p_scan.add_argument("--max-events", type=int, default=0)
    p_scan.add_argument("--k-twins", type=int, default=8)
    p_scan.add_argument("--d-min", type=int, default=200)
    p_scan.add_argument("--d-max", type=int, default=500)
    p_scan.add_argument("--no-band-fallback", action="store_true")
    p_scan.add_argument("--n-perm", type=int, default=1000)
    p_scan.add_argument("--n-boot", type=int, default=1000)
    p_scan.add_argument("--seed", type=int, default=42)
    p_scan.add_argument("--out-json", default=None)
    p_scan.set_defaults(func=cmd_scan)

    args = ap.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
