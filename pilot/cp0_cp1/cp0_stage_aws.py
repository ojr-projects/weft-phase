#!/usr/bin/env python3
"""CP0 AWS Datacenter Staging Script (zero hostnames/secrets).

Downloads Stage-1 large-tier datasets directly on an EC2 box (<= 15 GB local/box budget),
verifies byte sizes and transfer speeds, and writes results/cp0_downloads_aws.json.
Uses 3 parallel workers (DEV_INSIGHTS §5.4). Does NOT compute any CP1/G1 statistics.
"""
from __future__ import annotations

import concurrent.futures
import json
import subprocess
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
OUT_JSON = REPO_ROOT / "results" / "cp0_downloads_aws.json"

AWS_DOWNLOADS = [
    # Human references & masks (fast direct pull on EC2 rather than uploading from WSL)
    ("hg38_fa_gz", "ref/hg38.fa.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz"),
    ("hg38_rmsk", "ref/hg38_rmsk.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz"),
    ("hg38_umap_k50", "ref/hg38_k50.umap.bed.gz", "https://bismap.hoffmanlab.org/raw/hg38/k50.umap.bed.gz"),
    ("hg38_simpleRepeat", "ref/hg38_simpleRepeat.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/simpleRepeat.txt.gz"),
    ("hg18ToHg38_chain", "ref/hg18ToHg38.over.chain.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz"),
    # Human tracks
    ("gse296340_ns_rep1_umap", "tracks/GSM8968767_Hela-NS-chem-1_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968767/suppl/GSM8968767_Hela-NS-chem-1_umap.bw"),
    ("gse296340_ns_rep2_umap", "tracks/GSM8968768_Hela-NS-chem-2_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968768/suppl/GSM8968768_Hela-NS-chem-2_umap.bw"),
    ("gse296340_m_rep1_umap", "tracks/GSM8968769_Hela-M-chem-1_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968769/suppl/GSM8968769_Hela-M-chem-1_umap.bw"),
    ("gse296340_m_rep2_umap", "tracks/GSM8968770_Hela-M-chem-2_umap.bw", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8968nnn/GSM8968770/suppl/GSM8968770_Hela-M-chem-2_umap.bw"),
    ("gse36979_mnase_147", "tracks/GSE36979_mnase_mids_combined_147.wig.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE36nnn/GSE36979/suppl/GSE36979_mnase_mids_combined_147.wig.gz"),
    # Mouse mm9 references & masks
    ("mm9_fa_gz", "ref/mm9.fa.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/mm9.fa.gz"),
    ("mm9_chromOut_rmsk", "ref/mm9_chromOut.tar.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/bigZips/chromOut.tar.gz"),
    ("mm9_umap_k50", "ref/mm9_k50.umap.bed.gz", "https://bismap.hoffmanlab.org/raw/mm9/k50.umap.bed.gz"),
    ("mm9_simpleRepeat", "ref/mm9_simpleRepeat.txt.gz", "https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/simpleRepeat.txt.gz"),
    # Mouse GSE82127 tracks
    ("gse82127_chem_unique", "tracks/GSM2183909_unique.map_95pc.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183909/suppl/GSM2183909_unique.map_95pc.txt.gz"),
    ("gse82127_chem_ncpscore", "tracks/GSM2183909_Chemical_NCPscore.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183909/suppl/GSM2183909_Chemical_NCPscore.txt.gz"),
    ("gse82127_mnase_h4_score", "tracks/GSM2183910_MNase-H4_centerScore.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2183nnn/GSM2183910/suppl/GSM2183910_MNase-H4_centerScore.txt.gz"),
]


def download_one(item: tuple[str, str, str]) -> dict:
    key, rel, url = item
    dest = DATA_DIR / rel
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        sz = dest.stat().st_size
        return {"key": key, "rel": rel, "status": "CACHED", "bytes": sz, "mb": round(sz / 1e6, 2), "sec": 0.0, "mb_per_s": None}
    part = dest.with_suffix(dest.suffix + ".part")
    t0 = time.time()
    cmd = ["curl", "-4", "-fSL", "--retry", "4", "--retry-delay", "3", "-A", "Mozilla/5.0 weft-phase-cp0", "-o", str(part), url]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    dt = max(time.time() - t0, 1e-3)
    if proc.returncode != 0 or not part.exists() or part.stat().st_size == 0:
        return {"key": key, "rel": rel, "status": f"FAILED (rc={proc.returncode}): {proc.stderr.strip()[:160]}", "bytes": 0, "mb": 0.0, "sec": round(dt, 2), "mb_per_s": 0.0}
    part.rename(dest)
    sz = dest.stat().st_size
    return {"key": key, "rel": rel, "status": "OK", "bytes": sz, "mb": round(sz / 1e6, 2), "sec": round(dt, 2), "mb_per_s": round((sz / 1e6) / dt, 2)}


def main() -> None:
    results = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
        for r in ex.map(download_one, AWS_DOWNLOADS):
            print(f"[{r['status']:6s}] {r['key']:26s} {r['mb']:8.2f} MB  ({r['sec']}s, {r['mb_per_s']} MB/s)", flush=True)
            results.append(r)
    tot = sum(r["bytes"] for r in results)
    report = {
        "total_bytes": tot,
        "total_gb": round(tot / 1e9, 3),
        "within_15gb_ceiling": tot <= 15_000_000_000,
        "failed": [r["key"] for r in results if r["status"] not in ("OK", "CACHED")],
        "items": results,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n")
    print(f"\nAWS staged total: {report['total_gb']} GB; failed: {report['failed']}", flush=True)


if __name__ == "__main__":
    main()
