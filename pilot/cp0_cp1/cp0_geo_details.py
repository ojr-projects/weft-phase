#!/usr/bin/env python3
"""Inspect GEO filelist.txt and individual GSM supplementary file URLs/sizes for Stage-1 series."""
from __future__ import annotations

import json
import re
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
INV = json.loads((REPO_ROOT / "results" / "cp0_inventory.json").read_text())
OUT_JSON = REPO_ROOT / "results" / "cp0_geo_details.json"


def fetch_text(url: str, max_bytes: int = 300_000) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": "weft-phase-cp0/1.0"})
    with urllib.request.urlopen(req, timeout=25) as resp:
        return resp.read(max_bytes).decode("utf-8", errors="replace")


def http_head(url: str) -> dict:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "weft-phase-cp0/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=20) as resp:
            cl = resp.headers.get("Content-Length")
            return {"status": resp.status, "bytes": int(cl) if cl and cl.isdigit() else None}
    except Exception as exc:
        return {"status": f"ERROR: {exc}", "bytes": None}


def main() -> None:
    out: dict = {}
    for gse in ["GSE36063", "GSE82127", "GSE296340", "GSE36979"]:
        prefix = gse[:-3] + "nnn"
        fl_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/suppl/filelist.txt"
        fl_txt = fetch_text(fl_url)
        gsms = INV["geo_series"][gse]["meta"].get("Series_sample_id", [])
        gsm_details = []
        for gsm in gsms:
            soft = fetch_text(
                f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}&targ=self&form=text&view=quick",
                max_bytes=80_000,
            )
            title = ""
            suppl = []
            proc = []
            chars = []
            for line in soft.splitlines():
                if line.startswith("!Sample_title = "):
                    title = line.split(" = ", 1)[1].strip()
                elif line.startswith("!Sample_supplementary_file"):
                    u = line.split(" = ", 1)[1].strip()
                    u_https = u.replace("ftp://ftp.ncbi.nlm.nih.gov/", "https://ftp.ncbi.nlm.nih.gov/")
                    suppl.append(u_https)
                elif line.startswith("!Sample_data_processing = "):
                    proc.append(line.split(" = ", 1)[1].strip())
                elif line.startswith("!Sample_characteristics_ch1 = "):
                    chars.append(line.split(" = ", 1)[1].strip())
            suppl_sized = []
            for u in suppl:
                if u and u.startswith("http"):
                    h = http_head(u)
                    suppl_sized.append({"url": u, "bytes": h["bytes"], "mb": round(h["bytes"] / 1e6, 2) if h["bytes"] else None, "status": h["status"]})
            gsm_details.append({"gsm": gsm, "title": title, "chars": chars, "processing": proc, "suppl": suppl_sized})
        out[gse] = {
            "filelist_txt": fl_txt.strip().splitlines(),
            "series_meta": INV["geo_series"][gse]["meta"],
            "samples": gsm_details,
        }
        print(f"\n=== {gse} ({len(gsms)} samples) ===")
        for line in out[gse]["filelist_txt"]:
            print("  FILELIST:", line)
        for s in gsm_details:
            print(f"  {s['gsm']}: {s['title']}")
            for sf in s["suppl"]:
                print(f"    -> {sf['url'].split('/')[-1]} ({sf['mb']} MB, status={sf['status']})")
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {OUT_JSON}")


if __name__ == "__main__":
    main()
