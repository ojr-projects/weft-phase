#!/usr/bin/env python3
"""AUDIT 3 (`VAULT_FINAL`) Dedicated Dyad Stager — GSE296340 Interphase Human Chemical Dyads (-1 bp).

Stages `data/staged/human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz` strictly on
`VAULT_FINAL` (`chr2, chr8, chr10, chr16, chr20`) from `GSM8968767_Hela-NS-chem-1_umap.bw`
and `GSM8968768_Hela-NS-chem-2_umap.bw` using the EXACT same pooled-median within split,
whole-147bp validity mask (`umap k50 == 1.0`, `~rmsk`, `~TRF`), `D_min = 200 bp` greedy thinning,
and `-1 bp` symmetry correction used on `DEV` and `VAL_DEV`.

GOVERNANCE LOCK (Steers 31 & 32):
- Committed BEFORE any `VAULT_FINAL` read.
- Requires explicit `--confirm-vault-unseal` CLI flag so it CANNOT execute accidentally.
- Emits raw unedited log (`results/audit3_vault_staging_raw_log.txt`) + provenance JSON
  (`results/audit3_vault_dyads_qc.json`) containing git HEAD, script SHA256s, compressed AND
  decompressed mask SHA256s, bigWig SHA256s, and output SHA256.
"""
from __future__ import annotations

import argparse
import gzip
import json
import sys
import time
import traceback
from pathlib import Path
import numpy as np

from audit3_vault_core import (
    ALL_TRANSITIVE_CORE_SCRIPTS,
    DATA_DIR,
    DEFAULT_LOCK_FILE,
    REPO_ROOT,
    RES_DIR,
    STAGED_DIR,
    ProvenanceLedger,
    build_split_masks,
    enforce_preflight_safeguards,
    get_target_chroms,
    load_hg_split,
    open_unique_raw_log,
    sha256_file,
)
from cp0_g03_dyads_and_acf import write_staged_coords
from dsp_core import ALL_FREQS, channel_signals, encode_seqs, greedy_thin_sorted, s1_coeffs
from sandbox_phase_mc import F0_IDX, wrap_deg

VAULT_SET, VAULT_LIST = get_target_chroms("VAULT_FINAL")


class _TeeStream:
    def __init__(self, orig, fh):
        self._orig = orig
        self._fh = fh

    def write(self, s: str) -> int:
        self._orig.write(s)
        self._fh.write(s)
        self._fh.flush()
        return len(s)

    def flush(self) -> None:
        self._orig.flush()
        self._fh.flush()


def _load_bw_rep_vault(bw_path: Path, win_ok: dict[str, np.ndarray], lens: dict[str, int], ledger: ProvenanceLedger):
    import pyBigWig

    bw_entry = ledger.record_input_before_read(bw_path, "gse296340_interphase_bigwig")
    bw = pyBigWig.open(str(bw_path))
    bw_chroms = bw.chroms()
    res: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    n_int_tot = 0
    widths_samp, gaps_samp = [], []
    seen_c = set()
    for c in VAULT_LIST:
        if c not in VAULT_SET:
            continue
        bw_c = c if c in bw_chroms else c.replace("chr", "")
        if bw_c not in bw_chroms:
            res[c] = (np.empty(0, dtype=np.int64), np.empty(0, dtype=np.float64))
            continue
        seen_c.add(c)
        ints = bw.intervals(bw_c) or []
        n_int_tot += len(ints)
        if len(ints) > 1 and len(widths_samp) < 100000:
            arr_st = np.fromiter((x[0] for x in ints), dtype=np.int64, count=len(ints))
            arr_en = np.fromiter((x[1] for x in ints), dtype=np.int64, count=len(ints))
            w = arr_en - arr_st
            g = np.diff((arr_st + arr_en) // 2)
            widths_samp.append(w[: min(50000, w.size)])
            if g.size:
                gaps_samp.append(g[: min(50000, g.size)])
        ok, L_c = win_ok[c], lens[c]
        pl, sl = [], []
        for st, en, val in ints:
            p = (st + en) // 2
            if 73 <= p < L_c - 74 and ok[p]:
                pl.append(p)
                sl.append(val)
        res[c] = (np.array(pl, dtype=np.int64), np.array(sl, dtype=np.float64))
    bw.close()

    ledger.update_input_chroms(bw_path, seen_c)
    w_all = np.concatenate(widths_samp) if widths_samp else np.array([0])
    g_all = np.concatenate(gaps_samp) if gaps_samp else np.array([0])
    frac_w1 = float(np.mean(w_all == 1))
    gap_p50 = float(np.median(g_all))
    if not (frac_w1 >= 0.95 and gap_p50 >= 100.0):
        raise RuntimeError(f"Unexpected non-sparse bigWig format in {bw_path.name}: frac_w1={frac_w1}, gap_p50={gap_p50}")
    return res, {
        "file": bw_path.name,
        "sha256": bw_entry["sha256"],
        "size_bytes": bw_entry["size_bytes"],
        "total_vault_intervals": int(n_int_tot),
        "frac_width_eq_1": round(frac_w1, 4),
        "nn_spacing_p50": gap_p50,
        "n_vault_whole147bp_valid_calls": int(sum(v[0].size for v in res.values())),
    }


def _measure_ww_phase(seqs: dict[str, str], dyads_by_c: dict[str, np.ndarray], shift: int = 0) -> float:
    ww_sum = np.zeros(146, dtype=np.float64)
    n_tot = 0
    for c in VAULT_LIST:
        dy = dyads_by_c[c] + shift
        s = seqs[c]
        dy = dy[(dy >= 74) & (dy < len(s) - 75)]
        for st in range(0, dy.size, 40000):
            sub = dy[st : min(st + 40000, dy.size)]
            ww, _ = channel_signals(encode_seqs([s[int(p) - 73 : int(p) + 74] for p in sub]))["WW-SS"]
            ww_sum += ww.sum(axis=0)
            n_tot += sub.size
    t_ww = np.arange(-72.5, 73.0, 1.0, dtype=np.float64)
    z = s1_coeffs((ww_sum / max(n_tot, 1))[None, :], t_ww, ALL_FREQS, detrend=True)[0]
    return round(wrap_deg(float(np.degrees(-np.angle(z[F0_IDX])))), 2)


def main() -> None:
    ap = argparse.ArgumentParser(description="AUDIT 3 (VAULT_FINAL) GSE296340 Dyad Stager")
    ap.add_argument("--confirm-vault-unseal", action="store_true", help="Required safety lock before reading VAULT_FINAL")
    ap.add_argument("--expected-head", type=str, default="", help="Required 40-char registered git HEAD hash (Steer 36)")
    ap.add_argument("--lock-file", type=str, default=str(DEFAULT_LOCK_FILE), help="Committed AUDIT3_LOCK.json path")
    ap.add_argument("--machine", type=str, default="aws_ec2", help="Machine label ('local' or 'aws_ec2')")
    args = ap.parse_args()

    out_tsv = STAGED_DIR / "human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz"
    out_json = RES_DIR / "audit3_vault_dyads_qc.json"
    bw1 = DATA_DIR / "tracks" / "GSM8968767_Hela-NS-chem-1_umap.bw"
    bw2 = DATA_DIR / "tracks" / "GSM8968768_Hela-NS-chem-2_umap.bw"
    all_scripts = [Path(__file__)] + [REPO_ROOT / s for s in ALL_TRANSITIVE_CORE_SCRIPTS]

    # Steer 36: check clean tree, HEAD, script hashes, bigWig hashes, and non-existing outputs BEFORE opening ANY file
    git_snap, _ = enforce_preflight_safeguards(
        confirm_vault_unseal=args.confirm_vault_unseal,
        expected_head=args.expected_head,
        lock_file=Path(args.lock_file),
        required_scripts=all_scripts,
        planned_outputs=[out_tsv, out_json],
        required_bigwigs={bw1.name: bw1, bw2.name: bw2},
    )

    log_path, _ = open_unique_raw_log(RES_DIR, "audit3_vault_staging_raw_log", args.machine, "stage")
    log_fh = open(log_path, "x", encoding="utf-8")
    orig_out, orig_err = sys.stdout, sys.stderr
    sys.stdout = _TeeStream(orig_out, log_fh)
    sys.stderr = _TeeStream(orig_err, log_fh)
    try:
        t0 = time.time()
        ledger = ProvenanceLedger(
            machine_label=args.machine,
            target_split="VAULT_FINAL",
            scripts=all_scripts,
            git_snapshot=git_snap,
            cli_argv=sys.argv,
        )
        ledger.print_header_to_log()

        hg38_fa = DATA_DIR / "shared" / "hg38.fa.gz"
        if not hg38_fa.exists():
            hg38_fa = DATA_DIR / "ref" / "hg38.fa.gz"
        rmsk_gz = DATA_DIR / "shared" / "hg38_rmsk.txt.gz"
        if not rmsk_gz.exists():
            rmsk_gz = DATA_DIR / "ref" / "hg38_rmsk.txt.gz"
        umap_gz = DATA_DIR / "ref" / "hg38_k50.umap.bed.gz"
        trf_gz = DATA_DIR / "ref" / "hg38_simpleRepeat.txt.gz"
        for fp in (hg38_fa, rmsk_gz, umap_gz, trf_gz, bw1, bw2):
            if not fp.exists():
                raise FileNotFoundError(f"Missing required input: {fp}")

        print("1. Loading hg38 VAULT_FINAL sequences & whole-147bp validity masks...", flush=True)
        vault_seqs, vault_lens = load_hg_split(hg38_fa, "VAULT_FINAL", ledger, "reference_fasta_hg38")
        base_masks, win_ok = build_split_masks(vault_seqs, vault_lens, "VAULT_FINAL", umap_gz, rmsk_gz, trf_gz, ledger)
        tot_bp = sum(vault_lens.values())
        base_bp = sum(int(base_masks[c].sum()) for c in VAULT_LIST)
        win_bp = sum(int(win_ok[c].sum()) for c in VAULT_LIST)
        print(f"   VAULT_FINAL bp={tot_bp:,} | base_valid={base_bp/tot_bp:.4f} | whole147_valid={win_bp/tot_bp:.4f}", flush=True)

        print("2. Loading GSE296340 interphase bigWigs (GSM8968767 & GSM8968768) strictly on VAULT_FINAL...", flush=True)
        rep1, st1 = _load_bw_rep_vault(bw1, win_ok, vault_lens, ledger)
        rep2, st2 = _load_bw_rep_vault(bw2, win_ok, vault_lens, ledger)

        all_sc, pooled = [], {}
        for c in VAULT_LIST:
            p = np.concatenate([rep1[c][0], rep2[c][0]])
            s = np.concatenate([rep1[c][1], rep2[c][1]])
            pooled[c] = (p, s)
            if s.size:
                all_sc.append(s)
        cat_sc = np.concatenate(all_sc)
        med = float(np.median(cat_sc))
        frac_ge_med = float(np.mean(cat_sc >= med))

        thinned_0, thinned_m1, per_chrom_counts = {}, {}, {}
        n_thin_0 = n_thin_m1 = 0
        for c in VAULT_LIST:
            p, s = pooled[c]
            k50 = s >= med
            p50, s50 = p[k50], s[k50]
            acc = greedy_thin_sorted(p50, s50, d_min=200)
            p0, s0 = p50[acc], s50[acc]
            thinned_0[c] = (p0, s0)
            n_thin_0 += int(p0.size)
            pm1 = p0 - 1
            ok_m1 = (pm1 >= 73) & (pm1 < vault_lens[c] - 74) & win_ok[c][np.clip(pm1, 0, vault_lens[c] - 1)]
            thinned_m1[c] = (pm1[ok_m1], s0[ok_m1])
            n_thin_m1 += int(ok_m1.sum())
            per_chrom_counts[c] = int(ok_m1.sum())

        out_tsv = STAGED_DIR / "human_gse296340_interphase_vault_dyads_shiftm1.tsv.gz"
        sha_out = write_staged_coords(out_tsv, thinned_m1)
        chroms_written = set()
        n_lines = 0
        with gzip.open(out_tsv, "rt", encoding="ascii") as fh:
            next(fh)
            for line in fh:
                cw = line.split("\t", 1)[0]
                assert cw in VAULT_SET, f"NON-VAULT CHROM WRITTEN: {cw}"
                chroms_written.add(cw)
                n_lines += 1
        if chroms_written != VAULT_SET or n_lines != n_thin_m1:
            raise RuntimeError(f"Staging verification failed: chroms={sorted(chroms_written)}, n_lines={n_lines}, expected={n_thin_m1}")

        phi0 = _measure_ww_phase(vault_seqs, {c: thinned_0[c][0] for c in VAULT_LIST}, shift=0)
        phim1 = _measure_ww_phase(vault_seqs, {c: thinned_m1[c][0] for c in VAULT_LIST}, shift=0)
        phim2 = _measure_ww_phase(vault_seqs, {c: thinned_m1[c][0] for c in VAULT_LIST}, shift=-1)
        print(f"   Staged {n_thin_m1:,} VAULT_FINAL (-1 bp) dyads -> {out_tsv.name} (sha256={sha_out})", flush=True)
        print(f"   WW-SS symmetry check: shift=0 -> {phi0}°, shift=-1 (ADOPTED) -> {phim1}°, shift=-2 -> {phim2}°", flush=True)

        ledger.record_output(out_tsv, "staged_vault_dyads")
        qc = {
            "stage": "AUDIT_3_VAULT_FINAL_DYAD_STAGING",
            "split": "VAULT_FINAL_ONLY (chr2, chr8, chr10, chr16, chr20)",
            "chroms_written": sorted(chroms_written),
            "vault_autosome_bp": tot_bp,
            "base_mask_pass_frac": round(base_bp / tot_bp, 4),
            "whole147_mask_pass_frac": round(win_bp / tot_bp, 4),
            "bigwig_reps": [st1, st2],
            "pooled_median_score": round(med, 4),
            "frac_ge_median": round(frac_ge_med, 4),
            "d_min_bp": 200,
            "n_thinned_shift0": n_thin_0,
            "n_thinned_shiftm1_whole147_valid": n_thin_m1,
            "per_chrom_counts": per_chrom_counts,
            "ww_ss_symmetry_phi_deg": {"shift_0_raw": phi0, "shift_m1_adopted": phim1, "shift_m2_check": phim2},
            "output_file": str(out_tsv.relative_to(REPO_ROOT)),
            "output_size_bytes": out_tsv.stat().st_size,
            "output_sha256": sha_out,
            "runtime_sec": round(time.time() - t0, 1),
            "provenance": ledger.to_dict(),
        }
        with open(out_json, "x", encoding="utf-8") as jfh:
            jfh.write(json.dumps(qc, indent=2) + "\n")
        ledger.record_output(out_json, "staged_vault_dyads_qc_json")
        ledger.print_to_log()
        print(f"=== FINISHED AUDIT 3 STAGING in {qc['runtime_sec']}s | qc_sha256={sha256_file(out_json)} ===", flush=True)
    except BaseException:
        traceback.print_exc()
        raise
    finally:
        sys.stdout, sys.stderr = orig_out, orig_err
        log_fh.close()


if __name__ == "__main__":
    main()
