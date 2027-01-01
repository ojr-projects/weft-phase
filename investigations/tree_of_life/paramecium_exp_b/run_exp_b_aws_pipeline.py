"""CLI orchestrator for Tier 1 #2 Paramecium Exp B AWS stream-and-discard pipeline.

Zero AST `assert` statements anywhere in this module (`python3 -O` safe).
Security rule: never embed or log EC2 hostnames, IPs, .pem paths, AWS account IDs,
or private S3 bucket names.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any, Mapping, Sequence

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.paramecium_exp_b.exp_b_guard import (
    DEFAULT_LOCK_PATH,
    DEFAULT_SIZING_JSON_PATH,
    load_paramecium_lock,
    sha256_file,
)
from investigations.tree_of_life.paramecium_exp_b.parties_bridge import (
    EXPECTED_DEV_IESS,
    PARAMECIUMDB_MAC_51_FA_URL,
    build_parties_cli_commands,
    resolve_ena_fastq_urls,
    run_single_library_parties_pipeline,
    stage_paramecium_references,
)

B0_RES_RUNS: tuple[str, ...] = ("ERR2010816",)
B0_REP_RUNS: tuple[str, ...] = ("ERR2010819", "ERR2010817", "ERR2010820")
B1_CORE_RUNS: tuple[str, ...] = (
    "ERR2010816",
    "ERR2010819",
    "ERR2010817",
    "ERR2010820",
    "ERR12053504",
    "ERR12053505",
    "ERR12053506",
    "ERR12053507",
)
ALLOWED_CORE_BUCKETS = frozenset({"bucket_1_wgs_core_iswi1", "bucket_1_wgs_core_icop"})
EXCLUDED_PROJECTS = frozenset({"PRJEB12406", "PRJEB12406_dedup_reference"})

_RSS_KB_RE = re.compile(r"Maximum resident set size \(kbytes\):\s*(\d+)")
_REDACT_PATTERNS: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(r"\bs3://[^\s\"']+"), "s3://<REDACTED>"),
    (re.compile(r"\b\d{1,3}(?:\.\d{1,3}){3}\b"), "<REDACTED_IP>"),
    (re.compile(r"\bec2-[0-9A-Za-z.-]+\.amazonaws\.com\b"), "<REDACTED_HOST>"),
    (re.compile(r"\bip-[0-9-]+(?:\.[a-z0-9.-]+)?\b"), "<REDACTED_HOST>"),
    (re.compile(r"arn:aws:[^:\s]*:[^:\s]*:\d{12}:[^\s\"']*"), "<REDACTED_ARN>"),
    (re.compile(r"[^\s\"']+\.pem\b"), "<REDACTED_PEM>"),
)


def sanitize_text(text: str) -> str:
    """Redact IPs, EC2 hostnames, .pem paths, ARNs, and S3 URIs from log strings."""
    out = text
    for pattern, repl in _REDACT_PATTERNS:
        out = pattern.sub(repl, out)
    return out


def sanitize_obj(obj: Any) -> Any:
    """Recursively sanitize telemetry/manifest objects before JSON serialization."""
    if isinstance(obj, str):
        return sanitize_text(obj)
    if isinstance(obj, list):
        return [sanitize_obj(x) for x in obj]
    if isinstance(obj, dict):
        return {k: sanitize_obj(v) for k, v in obj.items()}
    return obj


def load_core_wgs_inventory(sizing_json_path: Path | str) -> dict[str, dict[str, Any]]:
    """Load allowed Exp B core WGS run metadata from sizing JSON (excluding PRJEB12406 & RNA)."""
    p = Path(sizing_json_path)
    if not p.is_file():
        raise FileNotFoundError(f"Sizing JSON not found: {p}")
    data = json.loads(p.read_text(encoding="utf-8"))
    ena_projects = data.get("ena_projects", {})
    allowed: dict[str, dict[str, Any]] = {}
    for proj_key, proj_obj in ena_projects.items():
        if proj_key in EXCLUDED_PROJECTS:
            continue
        for run in proj_obj.get("runs", []):
            acc = run.get("run_accession", "")
            bucket = run.get("bucket", "")
            role = run.get("pipeline_role", "")
            study = run.get("study_accession", "")
            if study in EXCLUDED_PROJECTS:
                continue
            if bucket.startswith("bucket_3_") or role == "exclude_transcriptomic":
                continue
            if bucket in ALLOWED_CORE_BUCKETS and role == "primary_wgs_miret_milord":
                allowed[acc] = dict(run)
    missing = [r for r in B1_CORE_RUNS if r not in allowed]
    if missing:
        raise RuntimeError(f"Sizing JSON missing expected core WGS runs: {missing}")
    return allowed


def resolve_mode_runs(
    mode: str | None,
    explicit_runs: Sequence[str] | None,
    inventory: Mapping[str, Mapping[str, Any]],
) -> list[str]:
    """Resolve exact ordered run list for `--mode` or `--runs`, rejecting excluded runs."""
    if explicit_runs:
        selected: list[str] = []
        seen: set[str] = set()
        for acc in explicit_runs:
            clean = acc.strip()
            if clean not in inventory:
                raise ValueError(
                    f"Run {clean!r} is not an allowed primary Exp B core WGS run "
                    "(PRJEB12406, transcriptomic RNA, and non-core runs are strictly rejected)."
                )
            if clean not in seen:
                seen.add(clean)
                selected.append(clean)
        return selected

    if mode == "b0-res":
        return list(B0_RES_RUNS)
    if mode == "b0-rep":
        return list(B0_REP_RUNS)
    if mode == "b1-core":
        return list(B1_CORE_RUNS)
    raise ValueError(f"Must specify one of --mode {{b0-res,b0-rep,b1-core}} or --runs; got mode={mode!r}")


def is_run_already_verified(out_dir: Path | str, run_accession: str, expected_lock_sha: str) -> bool:
    """Return True iff `<out_dir>/<run>/run_manifest.json` exists and all output SHA256s verify."""
    run_out = Path(out_dir) / run_accession
    manifest_p = run_out / "run_manifest.json"
    if not manifest_p.is_file():
        return False
    try:
        manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return False
    if manifest.get("status") != "COMPLETED_VERIFIED":
        return False
    if manifest.get("run_accession") != run_accession:
        return False
    if manifest.get("lock_manifest_sha256") != expected_lock_sha:
        return False
    if manifest.get("miret_ies_count") != EXPECTED_DEV_IESS or manifest.get("miret_vault_ies_count") != 0:
        return False
    outputs_sha = manifest.get("output_files_sha256")
    if not isinstance(outputs_sha, dict) or not outputs_sha:
        return False
    for rel_name, expected_sha in outputs_sha.items():
        fpath = run_out / rel_name
        if not fpath.is_file():
            return False
        if sha256_file(fpath) != expected_sha:
            return False
    return True


def probe_ec2_spot_interruption_notice(*, timeout_sec: float = 0.5) -> dict[str, Any]:
    """Query EC2 IMDSv2 Spot interruption notice endpoint safely (returns None off-EC2)."""
    imds_base = "http://169.254.169.254/latest"
    try:
        tok_req = urllib.request.Request(
            f"{imds_base}/api/token",
            method="PUT",
            headers={"X-aws-ec2-metadata-token-ttl-seconds": "60"},
        )
        with urllib.request.urlopen(tok_req, timeout=timeout_sec) as resp:
            token = resp.read().decode("utf-8").strip()
    except (urllib.error.URLError, TimeoutError, OSError):
        return {"imds_available": False, "spot_interruption_notice": None}

    try:
        act_req = urllib.request.Request(
            f"{imds_base}/meta-data/spot/instance-action",
            headers={"X-aws-ec2-metadata-token": token},
        )
        with urllib.request.urlopen(act_req, timeout=timeout_sec) as resp:
            body = resp.read().decode("utf-8", errors="replace").strip()
            return {"imds_available": True, "spot_interruption_notice": sanitize_text(body)}
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            return {"imds_available": True, "spot_interruption_notice": None}
        return {"imds_available": True, "spot_interruption_notice": f"http_{exc.code}"}
    except (urllib.error.URLError, TimeoutError, OSError):
        return {"imds_available": True, "spot_interruption_notice": None}


def run_with_time_v(cmd: Sequence[str], *, time_bin: str = "/usr/bin/time") -> dict[str, Any]:
    """Execute a command wrapped in `/usr/bin/time -v` to capture peak RSS and wall seconds."""
    use_time = Path(time_bin).is_file()
    full_cmd = [time_bin, "-v", *cmd] if use_time else list(cmd)
    t0 = time.monotonic()
    proc = subprocess.run(
        full_cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        encoding="utf-8",
        errors="replace",
        check=False,
    )
    elapsed = round(time.monotonic() - t0, 3)
    peak_rss_mb: float | None = None
    if use_time:
        m = _RSS_KB_RE.search(proc.stderr)
        if m:
            peak_rss_mb = round(int(m.group(1)) / 1024.0, 2)
    if proc.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\n"
            f"STDERR: {sanitize_text(proc.stderr[-1500:])}"
        )
    return {
        "wall_sec": elapsed,
        "peak_rss_mb": peak_rss_mb,
        "time_v_used": use_time,
    }


class ScratchDiskMonitor:
    """Background `du`/`df` sampler recording peak scratch disk usage in GB."""

    def __init__(self, target_dir: Path | str, interval_sec: float = 2.0) -> None:
        self.target_dir = Path(target_dir)
        self.interval_sec = max(0.2, float(interval_sec))
        self.peak_dir_gb = 0.0
        self.peak_mount_used_gb = 0.0
        self.samples = 0
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None

    def sample_once(self) -> None:
        if self.target_dir.exists():
            total_bytes = 0
            for root, _, files in os.walk(self.target_dir):
                for fname in files:
                    try:
                        total_bytes += (Path(root) / fname).stat().st_size
                    except OSError:
                        pass
            self.peak_dir_gb = max(self.peak_dir_gb, total_bytes / 1_000_000_000.0)
            try:
                usage = shutil.disk_usage(self.target_dir)
                self.peak_mount_used_gb = max(self.peak_mount_used_gb, usage.used / 1_000_000_000.0)
            except OSError:
                pass
            self.samples += 1

    def _loop(self) -> None:
        while not self._stop.is_set():
            self.sample_once()
            self._stop.wait(self.interval_sec)

    def __enter__(self) -> ScratchDiskMonitor:
        self.sample_once()
        self._thread = threading.Thread(target=self._loop, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self._stop.set()
        if self._thread is not None:
            self._thread.join(timeout=5.0)
        self.sample_once()


def build_dry_run_plan(
    selected_runs: Sequence[str],
    inventory: Mapping[str, Mapping[str, Any]],
    lock: Mapping[str, Any],
    *,
    mode: str | None,
    scratch_dir: Path,
    ref_dir: Path,
    out_dir: Path,
    threads: int,
    parties_threads: int = 4,
    mac_fasta_override: Path | None = None,
    parties_bin: str,
) -> dict[str, Any]:
    """Generate a sanitized dry-run execution plan without downloading or executing tools."""
    stub_ref_manifest = {
        "files": {
            "mac_fasta": str(ref_dir / "ptetraurelia_mac_51.fa"),
            "mac_with_ies_fasta": str(ref_dir / "ptetraurelia_mac_51_with_ies.fa"),
            "dev_ies_mac_gff3": str(ref_dir / "dev_ies_mac.gff3"),
            "dev_ies_mac_with_ies_gff3": str(ref_dir / "dev_ies_mac_with_ies.gff3"),
            "dev_mac_seq_list": str(ref_dir / "dev_scaffolds_mac.list"),
            "dev_mac_with_ies_seq_list": str(ref_dir / "dev_scaffolds_mac_with_ies.list"),
        }
    }
    plan_runs: list[dict[str, Any]] = []
    for acc in selected_runs:
        meta = inventory[acc]
        already_done = is_run_already_verified(out_dir, acc, lock["manifest_sha256"])
        urls = resolve_ena_fastq_urls(acc, allow_live_api=False)
        cmds = build_parties_cli_commands(
            stub_ref_manifest,
            scratch_dir / acc / f"{acc}.mac.dev.bam",
            scratch_dir / acc / f"{acc}.mac_with_ies.dev.bam",
            scratch_dir / acc / "miret_work",
            scratch_dir / acc / "milord_work",
            threads=parties_threads,
            parties_bin=parties_bin,
        )
        plan_runs.append({
            "run_accession": acc,
            "study_accession": meta.get("study_accession"),
            "condition": meta.get("condition"),
            "bucket": meta.get("bucket"),
            "effective_download_gb_dec": meta.get("effective_download_gb_dec"),
            "fastq_urls": urls,
            "fastq_md5": meta.get("fastq_md5"),
            "already_verified_skip": already_done,
            "parties_commands": cmds,
        })
    return sanitize_obj({
        "schema_version": "PARAMECIUM_EXPB_DRY_RUN_PLAN_v1",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "mode": mode or "explicit_runs",
        "lock_mode": lock["mode"],
        "vault_final_sealed": lock["vault_final_sealed"],
        "lock_manifest_sha256": lock["manifest_sha256"],
        "dev_scaffolds": len(lock["dev_scaffolds"]),
        "vault_final_scaffolds": len(lock["vault_final_scaffolds"]),
        "expected_dev_ies": EXPECTED_DEV_IESS,
        "threads": threads,
        "parties_threads": parties_threads,
        "mac_fasta_override": str(mac_fasta_override) if mac_fasta_override is not None else None,
        "mac_fasta_source": str(mac_fasta_override) if mac_fasta_override is not None else PARAMECIUMDB_MAC_51_FA_URL,
        "scratch_dir": str(scratch_dir),
        "ref_dir": str(ref_dir),
        "out_dir": str(out_dir),
        "n_runs_selected": len(plan_runs),
        "total_effective_gb_dec": round(sum(float(r["effective_download_gb_dec"] or 0.0) for r in plan_runs), 3),
        "runs": plan_runs,
    })


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Tier 1 #2 Paramecium Exp B DEV-guarded AWS stream-and-discard pipeline."
    )
    parser.add_argument("--mode", choices=["b0-res", "b0-rep", "b1-core"], default=None)
    parser.add_argument("--runs", nargs="+", default=None, help="Explicit subset of core WGS ERR accessions.")
    parser.add_argument("--scratch-dir", default="/mnt/nvme/work")
    parser.add_argument("--ref-dir", default="/mnt/nvme/refs")
    parser.add_argument("--out-dir", default=str(Path.home() / "exp_b_out"))
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--parties-threads", type=int, default=4, help="Forked Perl worker threads for ParTIES Insert/MIRET/MILORD.")
    parser.add_argument("--mac-fasta", default=None, help="Optional pre-downloaded verified strain-51 ptetraurelia_mac_51.fa.")
    parser.add_argument("--lock", default=str(DEFAULT_LOCK_PATH))
    parser.add_argument("--sizing-json", default=str(DEFAULT_SIZING_JSON_PATH))
    parser.add_argument("--parties-bin", default="parties")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--auto-shutdown", action="store_true")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.threads < 1:
        raise ValueError(f"--threads must be >= 1, got {args.threads}")
    if args.parties_threads < 1:
        raise ValueError(f"--parties-threads must be >= 1, got {args.parties_threads}")

    lock = load_paramecium_lock(args.lock)
    inventory = load_core_wgs_inventory(args.sizing_json)
    selected_runs = resolve_mode_runs(args.mode, args.runs, inventory)
    scratch_dir = Path(os.path.expanduser(args.scratch_dir))
    ref_dir = Path(os.path.expanduser(args.ref_dir))
    out_dir = Path(os.path.expanduser(args.out_dir))
    mac_fasta_override = Path(os.path.expanduser(args.mac_fasta)) if args.mac_fasta else None

    if args.dry_run:
        plan = build_dry_run_plan(
            selected_runs, inventory, lock, mode=args.mode,
            scratch_dir=scratch_dir, ref_dir=ref_dir, out_dir=out_dir,
            threads=args.threads, parties_threads=args.parties_threads,
            mac_fasta_override=mac_fasta_override, parties_bin=args.parties_bin,
        )
        print(json.dumps(plan, indent=2))
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    scratch_dir.mkdir(parents=True, exist_ok=True)
    ref_manifest = stage_paramecium_references(
        ref_dir, lock, threads=args.threads, parties_threads=args.parties_threads,
        mac_fasta_override=mac_fasta_override, parties_bin=args.parties_bin,
    )
    ref_manifest_sha = sha256_file(ref_dir / "reference_manifest.json")

    batch_t0 = time.monotonic()
    batch_results: list[dict[str, Any]] = []
    for acc in selected_runs:
        spot_probe = probe_ec2_spot_interruption_notice()
        if spot_probe.get("spot_interruption_notice"):
            raise RuntimeError(
                f"EC2 Spot interruption notice detected before {acc}; aborting cleanly to preserve checkpoints."
            )
        if is_run_already_verified(out_dir, acc, lock["manifest_sha256"]):
            batch_results.append({"run_accession": acc, "status": "SKIPPED_ALREADY_VERIFIED"})
            continue

        run_t0 = time.monotonic()
        with ScratchDiskMonitor(scratch_dir / acc, interval_sec=2.0) as disk_mon:
            res = run_single_library_parties_pipeline(
                acc, inventory[acc], ref_manifest, lock,
                scratch_dir=scratch_dir, out_dir=out_dir, threads=args.threads,
                parties_threads=args.parties_threads, parties_bin=args.parties_bin,
                cmd_runner=run_with_time_v,
            )
        wall_sec = round(time.monotonic() - run_t0, 3)

        rss_vals = [
            v for v in (
                res["mac_alignment"].get("align_metrics", {}).get("peak_rss_mb"),
                res["mac_with_ies_alignment"].get("align_metrics", {}).get("peak_rss_mb"),
                res["stage_metrics"].get("miret", {}).get("peak_rss_mb"),
                res["stage_metrics"].get("milord", {}).get("peak_rss_mb"),
            ) if isinstance(v, (int, float))
        ]
        peak_rss_mb = max(rss_vals) if rss_vals else None
        fetch_bytes = sum(int(f["bytes"]) for f in res["fastq_fetch"])
        fetch_sec = sum(float(f["elapsed_sec"]) for f in res["fastq_fetch"])
        ingress_mb_s = round((fetch_bytes / 1_000_000.0) / max(fetch_sec, 1e-6), 3)

        telemetry = sanitize_obj({
            "schema_version": "PARAMECIUM_EXPB_RUN_TELEMETRY_v1",
            "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "run_accession": acc,
            "condition": inventory[acc].get("condition"),
            "threads": args.threads,
            "parties_threads": args.parties_threads,
            "wall_sec": wall_sec,
            "peak_rss_mb": peak_rss_mb,
            "ingress_mb_per_sec": ingress_mb_s,
            "peak_nvme_scratch_gb": round(disk_mon.peak_dir_gb, 3),
            "peak_mount_used_gb": round(disk_mon.peak_mount_used_gb, 3),
            "mac_properly_paired_rate": res["mac_alignment"]["flagstat"]["properly_paired_rate"],
            "mac_with_ies_properly_paired_rate": res["mac_with_ies_alignment"]["flagstat"]["properly_paired_rate"],
            "miret_ies_count": res["miret_ies_count"],
            "miret_vault_ies_count": res["miret_vault_ies_count"],
            "milord_alt_junction_count": res["milord_alt_junction_count"],
            "milord_vault_junction_count": res["milord_vault_junction_count"],
            "output_total_mb": res["output_total_mb"],
            "output_under_50mb": res["output_under_50mb"],
            "spot_probe": probe_ec2_spot_interruption_notice(),
        })
        manifest = sanitize_obj({
            "schema_version": "PARAMECIUM_EXPB_RUN_MANIFEST_v1",
            "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "status": "COMPLETED_VERIFIED",
            "run_accession": acc,
            "lock_manifest_sha256": lock["manifest_sha256"],
            "reference_manifest_sha256": ref_manifest_sha,
            "raw_fastq_inputs": res["fastq_fetch"],
            "miret_ies_count": res["miret_ies_count"],
            "miret_vault_ies_count": res["miret_vault_ies_count"],
            "milord_alt_junction_count": res["milord_alt_junction_count"],
            "output_files_sha256": res["output_files_sha256"],
            "output_total_mb": res["output_total_mb"],
        })
        run_out = out_dir / acc
        (run_out / "run_telemetry.json").write_text(json.dumps(telemetry, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        (run_out / "run_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        batch_results.append({"run_accession": acc, "status": "COMPLETED_VERIFIED", "wall_sec": wall_sec})

    batch_summary = sanitize_obj({
        "schema_version": "PARAMECIUM_EXPB_BATCH_SUMMARY_v1",
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "mode": args.mode or "explicit_runs",
        "lock_manifest_sha256": lock["manifest_sha256"],
        "reference_manifest_sha256": ref_manifest_sha,
        "threads": args.threads,
        "parties_threads": args.parties_threads,
        "total_wall_sec": round(time.monotonic() - batch_t0, 3),
        "runs": batch_results,
    })
    (out_dir / "batch_summary.json").write_text(json.dumps(batch_summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(batch_summary, indent=2))

    if args.auto_shutdown:
        subprocess.run(["sudo", "shutdown", "-h", "now"], check=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
