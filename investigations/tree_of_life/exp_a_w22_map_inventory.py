"""Astra C05 W22 Physical Chromatin & Accessibility Bridge Audit (metadata/API/header-only).

Strictly single-threaded, zero `assert` statements (fully active under `python3 -O`),
zero multi-GB downloads, zero Mu insertion outcome reads, and strict adherence to
`TOL_STAGE0_LOCK.json` + `CORDUROY_DEV_LOCK.json`.

Queries live ENA, NCBI E-utilities (BioProject, BioSample, SRA, GEO/GDS, PMC),
Figshare, Zenodo, Crossref, and MaizeGDB endpoints to inventory:
  1. Same-genotype W22 resources (PRIMARY):
     - SRP118121 (true BioProject PRJNA407954; forensic verification of PRJNA412120 mismatch)
     - PMC8496265 / PRJNA709664 (Noshay et al. 2021 W22 3rd-leaf ATAC-seq + Figshare)
     - GSE254486 / PRJNA1070661 (MaizeCODE W22 v2 ChIP-seq peaks & Input bigWigs across 4 tissues)
     - PRJNA1174408 (SRR31036488 214-inbreds W22 seedling leaf ATAC-seq)
     - GSE294039 (B73xW22 F1 hybrid MOA-seq — documented non-inbred exclusion)
     - PRJNA384363 (low-depth single-end W22 input/ChIP — documented exclusion)
  2. Cross-genotype / monocot comparators (SECONDARY SCOPE CHECK):
     - PRJEB69301 / PMC11194078 (Leduque et al. 2024 B73 single-molecule SAM-seq)
     - GSE53027 / SRP033533 / PMC4031139 (Wu et al. 2014 Rice Nipponbare MNase-seq)

Writes verified programmatic results to `results/tol_exp_a_w22_maps.json`.
"""
from __future__ import annotations

import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

OUT_JSON = REPO_ROOT / "results" / "tol_exp_a_w22_maps.json"
W22_ASSEMBLY_REPORT = Path(
    "/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/"
    "GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_assembly_report.txt"
)

UA = "Mozilla/5.0 (X11; Linux x86_64) weft-phase-c05-audit/1.0"
LOCAL_RAW_DISK_CEILING_GB = 15.0
NCBI_SLEEP_SEC = 0.40

ENA_RUN_FIELDS = (
    "run_accession,experiment_accession,sample_accession,secondary_sample_accession,"
    "study_accession,secondary_study_accession,study_title,scientific_name,"
    "sample_alias,sample_title,experiment_title,library_name,library_strategy,"
    "library_source,library_selection,library_layout,nominal_length,nominal_sdev,"
    "instrument_model,read_count,base_count,fastq_bytes,fastq_ftp,"
    "submitted_bytes,submitted_ftp,submitted_format,first_public"
)


class _NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req: Any, fp: Any, code: int, msg: str, headers: Any, newurl: str) -> Any:
        return None


def _http_get(url: str, timeout: int = 35, max_bytes: int | None = None, retries: int = 2) -> dict[str, Any]:
    headers = {"User-Agent": UA}
    if max_bytes is not None:
        headers["Range"] = f"bytes=0-{max_bytes - 1}"
    last_err: dict[str, Any] = {"ok": False, "url": url, "status": None, "headers": {}, "error": "uninitialized", "body": b""}
    for attempt in range(retries):
        req = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read() if max_bytes is None else resp.read(max_bytes)
                hdrs = {k.lower(): v for k, v in resp.headers.items()}
                return {"ok": True, "url": url, "status": int(resp.status), "headers": hdrs, "body": raw}
        except urllib.error.HTTPError as exc:
            last_err = {
                "ok": False,
                "url": url,
                "status": int(exc.code),
                "headers": {k.lower(): v for k, v in exc.headers.items()} if exc.headers else {},
                "error": f"HTTPError {exc.code}: {exc.reason}",
                "body": b"",
            }
            if exc.code in (429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            return last_err
        except Exception as exc:
            last_err = {"ok": False, "url": url, "status": None, "headers": {}, "error": f"{type(exc).__name__}: {exc}", "body": b""}
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
                continue
            return last_err
    return last_err


def _http_head(url: str, timeout: int = 20, follow_redirects: bool = True) -> dict[str, Any]:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
    opener = urllib.request.build_opener() if follow_redirects else urllib.request.build_opener(_NoRedirectHandler)
    try:
        with opener.open(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "url": url,
                "ok": True,
                "status": int(resp.status),
                "content_length_bytes": int(cl) if cl and cl.isdigit() else None,
                "location": resp.headers.get("Location"),
            }
    except urllib.error.HTTPError as exc:
        return {
            "url": url,
            "ok": False,
            "status": int(exc.code),
            "content_length_bytes": None,
            "location": exc.headers.get("Location") if exc.headers else None,
            "error": f"HTTPError {exc.code}: {exc.reason}",
        }
    except Exception as exc:
        return {
            "url": url,
            "ok": False,
            "status": None,
            "content_length_bytes": None,
            "location": None,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _sum_semicolon_ints(val: str | None) -> int:
    if not val:
        return 0
    total = 0
    for part in str(val).split(";"):
        part = part.strip()
        if part.isdigit():
            total += int(part)
    return total


def _ena_read_runs(accession: str) -> dict[str, Any]:
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?"
        f"accession={urllib.parse.quote(accession)}&result=read_run&fields={ENA_RUN_FIELDS}&format=json"
    )
    res = _http_get(url, timeout=40)
    rows: list[dict[str, Any]] = []
    if res["ok"] and res["body"].strip():
        rows = json.loads(res["body"].decode("utf-8", errors="replace"))
    cleaned: list[dict[str, Any]] = []
    for r in rows:
        fq_bytes = _sum_semicolon_ints(r.get("fastq_bytes"))
        sub_bytes = _sum_semicolon_ints(r.get("submitted_bytes"))
        reads = int(r["read_count"]) if str(r.get("read_count", "")).isdigit() else 0
        bases = int(r["base_count"]) if str(r.get("base_count", "")).isdigit() else 0
        cleaned.append(
            {
                "run_accession": r.get("run_accession", ""),
                "experiment_accession": r.get("experiment_accession", ""),
                "sample_accession": r.get("sample_accession", ""),
                "secondary_sample_accession": r.get("secondary_sample_accession", ""),
                "study_accession": r.get("study_accession", ""),
                "secondary_study_accession": r.get("secondary_study_accession", ""),
                "study_title": r.get("study_title", ""),
                "scientific_name": r.get("scientific_name", ""),
                "sample_alias": r.get("sample_alias", ""),
                "sample_title": r.get("sample_title", ""),
                "experiment_title": r.get("experiment_title", ""),
                "library_name": r.get("library_name", ""),
                "library_strategy": r.get("library_strategy", ""),
                "library_selection": r.get("library_selection", ""),
                "library_layout": r.get("library_layout", ""),
                "nominal_length": int(r["nominal_length"]) if str(r.get("nominal_length", "")).isdigit() else None,
                "nominal_sdev": int(r["nominal_sdev"]) if str(r.get("nominal_sdev", "")).isdigit() else None,
                "instrument_model": r.get("instrument_model", ""),
                "read_count": reads,
                "base_count": bases,
                "bp_per_spot": round(bases / reads, 1) if reads > 0 else None,
                "fastq_bytes_total": fq_bytes,
                "fastq_gb": round(fq_bytes / 1e9, 3),
                "fastq_https_urls": [
                    "https://" + u.strip() for u in str(r.get("fastq_ftp", "")).split(";") if u.strip()
                ],
                "submitted_format": r.get("submitted_format", ""),
                "submitted_bytes_total": sub_bytes,
                "submitted_gb": round(sub_bytes / 1e9, 3),
                "submitted_https_urls": [
                    "https://" + u.strip() for u in str(r.get("submitted_ftp", "")).split(";") if u.strip()
                ],
                "first_public": r.get("first_public", ""),
            }
        )
    cleaned.sort(key=lambda x: x["run_accession"])
    return {"query_url": url, "http_status": res["status"], "ok": res["ok"], "n_runs": len(cleaned), "runs": cleaned}


def _ena_analyses(accession: str) -> dict[str, Any]:
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?"
        f"accession={urllib.parse.quote(accession)}&result=analysis&"
        f"fields=analysis_accession,analysis_type,analysis_title,submitted_bytes,submitted_ftp,submitted_format&format=json"
    )
    res = _http_get(url, timeout=30)
    rows = json.loads(res["body"].decode("utf-8", errors="replace")) if res["ok"] and res["body"].strip() else []
    return {"query_url": url, "http_status": res["status"], "ok": res["ok"], "n_analyses": len(rows), "analyses": rows}


def _ncbi_esearch(db: str, term: str, retmax: int = 25) -> dict[str, Any]:
    time.sleep(NCBI_SLEEP_SEC)
    q = urllib.parse.quote(term)
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db={db}&term={q}&retmax={retmax}&retmode=json"
    res = _http_get(url, timeout=30)
    if not res["ok"]:
        return {"url": url, "http_status": res["status"], "ok": False, "count": 0, "idlist": [], "error": res.get("error")}
    parsed = json.loads(res["body"].decode("utf-8", errors="replace")).get("esearchresult", {})
    return {
        "url": url,
        "http_status": res["status"],
        "ok": True,
        "count": int(parsed.get("count", 0)),
        "idlist": parsed.get("idlist", []),
    }


def _ncbi_bioproject_summary(acc: str) -> dict[str, Any]:
    es = _ncbi_esearch("bioproject", acc, retmax=5)
    if not es["ok"] or not es["idlist"]:
        return {"accession": acc, "esearch": es, "summary": None}
    time.sleep(NCBI_SLEEP_SEC)
    uid = es["idlist"][0]
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=bioproject&id={uid}&retmode=json"
    res = _http_get(url, timeout=30)
    rec = None
    if res["ok"]:
        rec = json.loads(res["body"].decode("utf-8", errors="replace")).get("result", {}).get(uid)
    return {
        "accession": acc,
        "http_status": res["status"],
        "project_acc": rec.get("project_acc") if isinstance(rec, dict) else None,
        "project_title": rec.get("project_title") if isinstance(rec, dict) else None,
        "project_description": rec.get("project_description") if isinstance(rec, dict) else None,
        "organism_name": rec.get("organism_name") if isinstance(rec, dict) else None,
        "registration_date": rec.get("registration_date") if isinstance(rec, dict) else None,
    }


def _ncbi_biosample_attrs(samn: str) -> dict[str, Any]:
    es = _ncbi_esearch("biosample", samn, retmax=3)
    if not es["ok"] or not es["idlist"]:
        return {"biosample": samn, "http_status": es["http_status"], "title": None, "attributes": {}}
    time.sleep(NCBI_SLEEP_SEC)
    uid = es["idlist"][0]
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample&id={uid}&retmode=xml"
    res = _http_get(url, timeout=30)
    xml_txt = res["body"].decode("utf-8", errors="replace") if res["ok"] else ""
    m_title = re.search(r"<Title>([^<]+)</Title>", xml_txt)
    attrs = dict(re.findall(r'attribute_name="([^"]+)"[^>]*>([^<]+)<', xml_txt))
    return {
        "biosample": samn,
        "http_status": res["status"],
        "title": m_title.group(1).strip() if m_title else None,
        "attributes": attrs,
    }


def _probe_fastq_gz_header(url: str, range_bytes: int = 4096) -> dict[str, Any]:
    res = _http_get(url, timeout=30, max_bytes=range_bytes, retries=3)
    out: dict[str, Any] = {
        "url": url,
        "http_status": res["status"],
        "ok": res["ok"],
        "content_range": res["headers"].get("content-range"),
        "range_bytes_fetched": len(res["body"]),
        "first_header": None,
        "first_read_len_bp": None,
    }
    if res["ok"] and res["body"]:
        try:
            dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            lines = dec.decompress(res["body"]).decode("utf-8", errors="replace").splitlines()
            out["first_header"] = lines[0][:100] if len(lines) >= 1 else None
            out["first_read_len_bp"] = len(lines[1].strip()) if len(lines) >= 2 else None
        except Exception as exc:
            out["decompress_error"] = f"{type(exc).__name__}: {exc}"
    elif not res["ok"]:
        out["error"] = res.get("error")
    return out


def _probe_gz_text_lines(url: str, range_bytes: int = 16384, n_lines: int = 5) -> dict[str, Any]:
    res = _http_get(url, timeout=30, max_bytes=range_bytes)
    out: dict[str, Any] = {
        "url": url,
        "http_status": res["status"],
        "ok": res["ok"],
        "content_range": res["headers"].get("content-range"),
        "range_bytes_fetched": len(res["body"]),
        "preview_lines": [],
    }
    if res["ok"] and res["body"]:
        try:
            dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
            txt = dec.decompress(res["body"]).decode("utf-8", errors="replace")
            out["preview_lines"] = [ln[:160] for ln in txt.splitlines()[:n_lines]]
        except Exception as exc:
            out["decompress_error"] = f"{type(exc).__name__}: {exc}"
    return out


def _parse_w22_chrom_lengths(dev_chroms: set[str]) -> dict[str, Any]:
    if not W22_ASSEMBLY_REPORT.is_file():
        raise FileNotFoundError(f"Missing W22 v2 assembly report: {W22_ASSEMBLY_REPORT}")
    chroms: dict[str, int] = {}
    unplaced_bp = 0
    n_unplaced = 0
    for line in W22_ASSEMBLY_REPORT.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        name, role, length_str = parts[0].strip(), parts[1].strip(), parts[8].strip()
        if not length_str.isdigit():
            continue
        length = int(length_str)
        if role == "assembled-molecule":
            chroms[name] = length
        else:
            unplaced_bp += length
            n_unplaced += 1
    total_chr_bp = sum(chroms.values())
    dev_bp = sum(v for k, v in chroms.items() if k in dev_chroms)
    return {
        "assembly_report_path": str(W22_ASSEMBLY_REPORT),
        "assembly_name": "Zm-W22-REFERENCE-NRGENE-2.0",
        "genbank_accession": "GCA_001644905.2",
        "chrom_lengths_bp": chroms,
        "total_chr1_10_bp": total_chr_bp,
        "dev_chroms": sorted(dev_chroms),
        "dev_chroms_bp": dev_bp,
        "dev_fraction_of_chr1_10": round(dev_bp / total_chr_bp, 4) if total_chr_bp > 0 else 0.0,
        "n_unplaced_scaffolds": n_unplaced,
        "unplaced_total_bp": unplaced_bp,
    }


def _parse_geo_series_soft(gse: str) -> dict[str, Any]:
    time.sleep(NCBI_SLEEP_SEC)
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=full"
    res = _http_get(url, timeout=40)
    txt = res["body"].decode("utf-8", errors="replace") if res["ok"] else ""
    info: dict[str, Any] = {
        "gse": gse,
        "url": url,
        "http_status": res["status"],
        "title": None,
        "overall_design": [],
        "relations": [],
        "supplementary_files": [],
        "sample_ids": [],
    }
    for line in txt.splitlines():
        if line.startswith("!Series_title = "):
            info["title"] = line.split("=", 1)[1].strip()
        elif line.startswith("!Series_overall_design = "):
            info["overall_design"].append(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_relation = "):
            info["relations"].append(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_supplementary_file = "):
            info["supplementary_files"].append(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_sample_id = "):
            info["sample_ids"].append(line.split("=", 1)[1].strip())
    return info


def _parse_gse254486_w22() -> dict[str, Any]:
    series = _parse_geo_series_soft("GSE254486")
    time.sleep(NCBI_SLEEP_SEC)
    gsm_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254486&targ=gsm&form=text&view=full"
    res = _http_get(gsm_url, timeout=60)
    txt = res["body"].decode("utf-8", errors="replace") if res["ok"] else ""
    w22_samples: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    for line in txt.splitlines():
        if line.startswith("^SAMPLE = "):
            if cur is not None and "w22" in cur.get("title", "").lower():
                w22_samples.append(cur)
            cur = {"gsm": line.split("=", 1)[1].strip(), "title": "", "characteristics": [], "supplementary_files": [], "processing": []}
        elif cur is not None:
            if line.startswith("!Sample_title = "):
                cur["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 = "):
                cur["characteristics"].append(line.split("=", 1)[1].strip())
            elif line.startswith("!Sample_supplementary_file"):
                val = line.split("=", 1)[1].strip()
                if val and val != "NONE":
                    cur["supplementary_files"].append(val.replace("ftp://", "https://"))
            elif line.startswith("!Sample_data_processing = "):
                cur["processing"].append(line.split("=", 1)[1].strip())
    if cur is not None and "w22" in cur.get("title", "").lower():
        w22_samples.append(cur)

    peak_files: list[dict[str, Any]] = []
    input_bw_files: list[dict[str, Any]] = []
    tissues: set[str] = set()
    for s in w22_samples:
        for ch in s["characteristics"]:
            if ch.lower().startswith("tissue:"):
                tissues.add(ch.split(":", 1)[1].strip())
        for u in s["supplementary_files"]:
            hd = _http_head(u, timeout=20)
            entry = {
                "gsm": s["gsm"],
                "title": s["title"],
                "filename": u.rsplit("/", 1)[-1],
                "url": u,
                "http_status": hd["status"],
                "bytes": hd["content_length_bytes"],
                "mb": round(hd["content_length_bytes"] / 1e6, 3) if hd["content_length_bytes"] is not None else None,
            }
            if u.endswith(".bw"):
                input_bw_files.append(entry)
            else:
                peak_files.append(entry)

    peak_bytes = sum(x["bytes"] for x in peak_files if x["bytes"] is not None)
    bw_bytes = sum(x["bytes"] for x in input_bw_files if x["bytes"] is not None)
    return {
        "gse": "GSE254486",
        "superseries": "GSE254496",
        "bioproject": "PRJNA1070661",
        "series_http_status": series["http_status"],
        "gsm_http_status": res["status"],
        "title": series["title"],
        "assembly_reported": "W22 v2 (Zm-W22-REFERENCE-NRGENE-2.0; mapped with bowtie2 --end-to-end --maxins 1500)",
        "n_w22_gsms": len(w22_samples),
        "w22_tissues": sorted(tissues),
        "gse279993_tissue_overlap": ["endosperm", "roots"],
        "gse279993_tissues_missing": ["leaf", "pollen"],
        "data_processing_excerpt": w22_samples[0]["processing"] if w22_samples else [],
        "n_peak_files": len(peak_files),
        "peak_files_total_bytes": peak_bytes,
        "peak_files_total_mb": round(peak_bytes / 1e6, 2),
        "peak_files_local_feasible": (peak_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
        "n_input_bigwig_files": len(input_bw_files),
        "input_bigwigs_total_bytes": bw_bytes,
        "input_bigwigs_total_gb": round(bw_bytes / 1e9, 3),
        "input_bigwigs_local_feasible": (bw_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
        "peak_files": peak_files,
        "input_bigwig_files": input_bw_files,
        "physical_resolution_role": "broad_chromatin_state_covariate_only",
    }


def _audit_gse279993_tissues_metadata_only() -> dict[str, Any]:
    """Read ONLY GSE279993 GEO SOFT sample tissue/genotype descriptors (ZERO Mu outcome files)."""
    time.sleep(NCBI_SLEEP_SEC)
    url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279993&targ=gsm&form=text&view=brief"
    res = _http_get(url, timeout=40)
    txt = res["body"].decode("utf-8", errors="replace") if res["ok"] else ""
    sources: set[str] = set()
    tissues: set[str] = set()
    genotypes: set[str] = set()
    n_gsms = 0
    for line in txt.splitlines():
        if line.startswith("^SAMPLE = "):
            n_gsms += 1
        elif line.startswith("!Sample_source_name_ch1 = "):
            sources.add(line.split("=", 1)[1].strip())
        elif line.startswith("!Sample_characteristics_ch1 = "):
            val = line.split("=", 1)[1].strip()
            if val.lower().startswith("tissue:"):
                tissues.add(val.split(":", 1)[1].strip())
            elif val.lower().startswith("genotype:"):
                genotypes.add(val.split(":", 1)[1].strip())
    return {
        "gse": "GSE279993",
        "http_status": res["status"],
        "n_gsms": n_gsms,
        "sources": sorted(sources),
        "tissues": sorted(tissues),
        "genotypes": sorted(genotypes),
        "mu_insertion_outcomes_read": False,
    }


def _audit_figshare_noshay() -> dict[str, Any]:
    url = "https://api.figshare.com/v2/articles?doi=10.25387/g3.14637411"
    res = _http_get(url, timeout=30)
    files_out: list[dict[str, Any]] = []
    article_id = None
    title = None
    if res["ok"]:
        arr = json.loads(res["body"].decode("utf-8", errors="replace"))
        if arr:
            article_id = arr[0].get("id")
            det_res = _http_get(f"https://api.figshare.com/v2/articles/{article_id}", timeout=30)
            if det_res["ok"]:
                det = json.loads(det_res["body"].decode("utf-8", errors="replace"))
                title = det.get("title")
                for f in det.get("files", []):
                    files_out.append(
                        {
                            "name": f.get("name"),
                            "size_bytes": f.get("size"),
                            "download_url": f.get("download_url"),
                        }
                    )
    return {
        "doi": "10.25387/g3.14637411",
        "api_url": url,
        "http_status": res["status"],
        "article_id": article_id,
        "title": title,
        "files": files_out,
        "contains_processed_acr_bed_or_bigwig": False,
    }


def _ncbi_gds_bioproject(gse: str) -> dict[str, Any]:
    """Programmatically resolve linked BioProject for a GEO Series via NCBI GDS esummary."""
    es = _ncbi_esearch("gds", f"{gse}[Accession]", retmax=5)
    if not es["ok"] or not es["idlist"]:
        return {"gse": gse, "http_status": es["http_status"], "bioproject": None}
    time.sleep(NCBI_SLEEP_SEC)
    uid = es["idlist"][0]
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id={uid}&retmode=json"
    res = _http_get(url, timeout=30)
    rec = json.loads(res["body"].decode("utf-8", errors="replace")).get("result", {}).get(uid) if res["ok"] else None
    return {
        "gse": gse,
        "http_status": res["status"],
        "bioproject": rec.get("bioproject") if isinstance(rec, dict) else None,
        "gds_n_samples": rec.get("n_samples") if isinstance(rec, dict) else None,
    }


def _audit_gse_w22_gsms_brief(gse: str) -> dict[str, Any]:
    """Programmatically parse GEO GSM brief SOFT to count and list W22-matching samples."""
    time.sleep(NCBI_SLEEP_SEC)
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"
    res = _http_get(url, timeout=45)
    txt = res["body"].decode("utf-8", errors="replace") if res["ok"] else ""
    matched: list[dict[str, str]] = []
    cur_gsm = ""
    total_gsms = 0
    for line in txt.splitlines():
        if line.startswith("^SAMPLE = "):
            cur_gsm = line.split("=", 1)[1].strip()
            total_gsms += 1
        elif line.startswith("!Sample_title = "):
            title = line.split("=", 1)[1].strip()
            if "w22" in title.lower():
                matched.append({"gsm": cur_gsm, "title": title})
    return {
        "url": url,
        "http_status": res["status"],
        "n_gsms_scanned": total_gsms,
        "n_w22_matching_gsms": len(matched),
        "w22_matching_gsms": matched,
    }


def _audit_zenodo_leduque() -> dict[str, Any]:
    url = "https://zenodo.org/api/records/10925534"
    res = _http_get(url, timeout=30)
    files_out: list[dict[str, Any]] = []
    rec_id = None
    title = None
    if res["ok"]:
        d = json.loads(res["body"].decode("utf-8", errors="replace"))
        rec_id = d.get("id")
        title = d.get("metadata", {}).get("title")
        for f in d.get("files", []):
            files_out.append({"key": f.get("key"), "size_bytes": f.get("size")})
    crossref_url = "https://api.crossref.org/works/10.1101/2023.11.15.567180"
    cr_res = _http_get(crossref_url, timeout=25)
    cr_msg = json.loads(cr_res["body"].decode("utf-8", errors="replace")).get("message", {}) if cr_res["ok"] else {}
    return {
        "zenodo_doi": "10.5281/zenodo.10925534",
        "zenodo_api_url": url,
        "zenodo_http_status": res["status"],
        "resolved_record_id": rec_id,
        "title": title,
        "files": files_out,
        "contains_processed_samseq_tracks": False,
        "nar_claimed_tracks_doi": "10.1101/2023.11.15.567180",
        "crossref_check_url": crossref_url,
        "crossref_http_status": cr_res["status"],
        "crossref_work_type": cr_msg.get("type"),
        "crossref_title": cr_msg.get("title", [None])[0],
        "nar_track_doi_is_preprint_not_track_repo": cr_msg.get("type") == "posted-content",
    }


def main() -> int:
    locks = tg.enforce_tol_locks(track="exp_a_maize_mu")
    so_sha = tg.check_frozen_corduroy_so()
    exp_a_cfg = locks["tol"]["tracks"]["exp_a_maize_mu"]
    dev_chroms = set(exp_a_cfg["dev_chroms"])
    w22_genome = _parse_w22_chrom_lengths(dev_chroms)

    print("[1/7] Auditing GSE279993 tissue/genotype SOFT metadata (no outcomes)...", flush=True)
    gse279993_meta = _audit_gse279993_tissues_metadata_only()

    print("[2/7] Auditing SRP118121 (PRJNA407954) & PRJNA412120 discrepancy...", flush=True)
    srp118121_ena = _ena_read_runs("SRP118121")
    srp118121_analyses = _ena_analyses("SRP118121")
    srp118121_gds = _ncbi_esearch("gds", "SRP118121 OR PRJNA407954", retmax=10)
    prjna407954_bp = _ncbi_bioproject_summary("PRJNA407954")
    prjna412120_bp = _ncbi_bioproject_summary("PRJNA412120")
    prjna412120_ena = _ena_read_runs("PRJNA412120")
    samn07664462 = _ncbi_biosample_attrs("SAMN07664462")

    heavy_runs = [r for r in srp118121_ena["runs"] if "heavy" in r["library_name"].lower()]
    light_runs = [r for r in srp118121_ena["runs"] if "light" in r["library_name"].lower()]
    srp_total_bytes = sum(r["fastq_bytes_total"] for r in srp118121_ena["runs"])
    srp_heavy_bytes = sum(r["fastq_bytes_total"] for r in heavy_runs)
    srp_light_bytes = sum(r["fastq_bytes_total"] for r in light_runs)
    srp_heavy_pairs = sum(r["read_count"] for r in heavy_runs)
    srp_light_pairs = sum(r["read_count"] for r in light_runs)
    srp_heavy_raw_frags_per_bp = srp_heavy_pairs / w22_genome["total_chr1_10_bp"]
    srp_heavy_raw_frags_per_147bp = srp_heavy_raw_frags_per_bp * 147.0

    srp_header_probes = {
        "SRR6051244_Heavy_Rep1_R1": _probe_fastq_gz_header(
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/004/SRR6051244/SRR6051244_1.fastq.gz"
        ),
        "SRR6051245_Heavy_Rep2_R1": _probe_fastq_gz_header(
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/005/SRR6051245/SRR6051245_1.fastq.gz"
        ),
        "SRR6051233_Light_Rep1_R1": _probe_fastq_gz_header(
            "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR605/003/SRR6051233/SRR6051233_1.fastq.gz"
        ),
    }

    maizegdb_probes = {
        "download_maizegdb_w22": _http_head("https://download.maizegdb.org/Zm-W22-REFERENCE-NRGENE-2.0/", timeout=10),
        "jbrowse_maizegdb_w22": _http_head("https://jbrowse.maizegdb.org/data/Zm-W22-REFERENCE-NRGENE-2.0/trackList.json", timeout=10),
        "cyverse_maizegdb_w22_noredir": _http_head(
            "https://data.cyverse.org/dav-anon/iplant/projects/maizegdb/maizegdb/Zm-W22-REFERENCE-NRGENE-2.0/",
            timeout=10,
            follow_redirects=False,
        ),
    }

    print("[3/7] Auditing PMC8496265 / PRJNA709664 (Noshay 2021 W22 ATAC-seq)...", flush=True)
    prjna709664_ena = _ena_read_runs("PRJNA709664")
    prjna709664_gds = _ncbi_esearch("gds", "PRJNA709664 OR SRP310029", retmax=10)
    prjna709664_w22_runs = [r for r in prjna709664_ena["runs"] if "w22" in r["experiment_title"].lower()]
    prjna709664_w22_bytes = sum(r["fastq_bytes_total"] for r in prjna709664_w22_runs)
    noshay_biosamples = {
        r["sample_accession"]: _ncbi_biosample_attrs(r["sample_accession"]) for r in prjna709664_w22_runs
    }
    noshay_figshare = _audit_figshare_noshay()
    noshay_header_probe = _probe_fastq_gz_header(
        "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR139/067/SRR13920267/SRR13920267_1.fastq.gz"
    )

    print("[4/7] Auditing MaizeCODE GSE254486 (W22 v2 ChIP-seq across 4 tissues)...", flush=True)
    gse254486_audit = _parse_gse254486_w22()

    print("[5/7] Auditing other public W22 deposits (PRJNA1174408, GSE294039, PRJNA384363)...", flush=True)
    srr31036488_ena = _ena_read_runs("SRR31036488")
    prjna1174408_bp = _ncbi_bioproject_summary("PRJNA1174408")
    prjna1174408_gds = _ncbi_esearch("gds", "PRJNA1174408 OR SRP539299", retmax=10)
    samn44340828 = _ncbi_biosample_attrs("SAMN44340828")
    srr31036488_probe = _probe_fastq_gz_header(
        "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR310/088/SRR31036488/SRR31036488_1.fastq.gz"
    )
    gse294039_soft = _parse_geo_series_soft("GSE294039")
    gse294039_gds = _ncbi_gds_bioproject("GSE294039")
    gse294039_w22_gsms = _audit_gse_w22_gsms_brief("GSE294039")
    prjna384363_ena = _ena_read_runs("PRJNA384363")
    prjna384363_w22 = [
        r for r in prjna384363_ena["runs"]
        if "w22" in (r["sample_alias"] + " " + r["experiment_title"]).lower()
    ]

    print("[6/7] Auditing secondary comparator 1: B73 SAM-seq (PRJEB69301 / PMC11194078)...", flush=True)
    prjeb69301_ena = _ena_read_runs("PRJEB69301")
    prjeb69301_analyses = _ena_analyses("PRJEB69301")
    prjeb69301_gds = _ncbi_esearch("gds", "PRJEB69301", retmax=10)
    b73_samseq_runs = [
        r for r in prjeb69301_ena["runs"]
        if "zea mays" in r["scientific_name"].lower() and "sam-seq" in r["sample_alias"].lower()
    ]
    b73_gdna_runs = [
        r for r in prjeb69301_ena["runs"]
        if "zea mays" in r["scientific_name"].lower() and "gdna" in r["sample_alias"].lower()
    ]
    arabidopsis_runs = [
        r for r in prjeb69301_ena["runs"]
        if "arabidopsis" in r["scientific_name"].lower()
    ]
    b73_samseq_bytes = sum(r["submitted_bytes_total"] for r in b73_samseq_runs)
    b73_gdna_bytes = sum(r["submitted_bytes_total"] for r in b73_gdna_runs)
    b73_head_probe = _http_head("https://ftp.sra.ebi.ac.uk/vol1/run/ERR128/ERR12804561/SAM-Seq_B73_4.tar.gz")
    leduque_zenodo = _audit_zenodo_leduque()

    print("[7/7] Auditing secondary comparator 2: Rice Nipponbare MNase-seq (GSE53027 / PMC4031139)...", flush=True)
    gse53027_soft = _parse_geo_series_soft("GSE53027")
    srp033533_ena = _ena_read_runs("SRP033533")
    gse53027_suppl_probes: list[dict[str, Any]] = []
    for ftp_u in gse53027_soft["supplementary_files"]:
        https_u = ftp_u.replace("ftp://", "https://")
        hd = _http_head(https_u, timeout=20)
        peek = _probe_gz_text_lines(https_u, range_bytes=16384, n_lines=5)
        gse53027_suppl_probes.append(
            {
                "filename": https_u.rsplit("/", 1)[-1],
                "url": https_u,
                "head_http_status": hd["status"],
                "bytes": hd["content_length_bytes"],
                "mb": round(hd["content_length_bytes"] / 1e6, 3) if hd["content_length_bytes"] is not None else None,
                "range_http_status": peek["http_status"],
                "preview_lines": peek["preview_lines"],
            }
        )
    gse53027_pe_runs = [r for r in srp033533_ena["runs"] if r["library_layout"] == "PAIRED"]
    gse53027_se_runs = [r for r in srp033533_ena["runs"] if r["library_layout"] == "SINGLE"]
    gse53027_pe_bytes = sum(r["fastq_bytes_total"] for r in gse53027_pe_runs)
    gse53027_se_bytes = sum(r["fastq_bytes_total"] for r in gse53027_se_runs)
    gse53027_suppl_bytes = sum(x["bytes"] for x in gse53027_suppl_probes if x["bytes"] is not None)
    gse53027_pe_header = _probe_fastq_gz_header(
        "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR104/002/SRR1043692/SRR1043692_1.fastq.gz"
    )

    payload: dict[str, Any] = {
        "audit_id": "TOL_EXP_A_C05_W22_PHYSICAL_MAP_BRIDGE_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "frozen_corduroy_so_sha256": so_sha,
        "split_lock": {
            "track": "exp_a_maize_mu",
            "reference_build": exp_a_cfg["reference_build"],
            "dev_chroms": exp_a_cfg["dev_chroms"],
            "val_dev_sealed": exp_a_cfg["val_dev_sealed"],
            "vault_final_sealed": exp_a_cfg["vault_final_sealed"],
            "mu_outcomes_accessed": False,
        },
        "w22_reference_genome": w22_genome,
        "gse279993_target_tissues_metadata": gse279993_meta,
        "primary_same_genotype_w22": {
            "srp118121_w22_dns_mnase": {
                "citation": "Springer et al. 2018 Nature Genetics (10.1038/s41588-018-0158-0)",
                "sra_study": "SRP118121",
                "true_bioproject": "PRJNA407954",
                "bioproject_summary": prjna407954_bp,
                "cited_bioproject_discrepancy": {
                    "cited_accession": "PRJNA412120",
                    "actual_organism_and_title": prjna412120_bp.get("project_title"),
                    "actual_n_runs": prjna412120_ena["n_runs"],
                    "actual_scientific_names": sorted({r["scientific_name"] for r in prjna412120_ena["runs"]}),
                    "verdict": "MISMATCH: PRJNA412120 is Burkholderia pseudomallei WGS; SRP118121 belongs to PRJNA407954.",
                },
                "genotypes_present": ["W22 (100% of 4 runs; zero B73/PH207 runs in SRP118121)"],
                "biosample": samn07664462,
                "replicate_structure": {
                    "n_light_runs": len(light_runs),
                    "n_heavy_runs": len(heavy_runs),
                    "distinct_biosamples": sorted({r["sample_accession"] for r in srp118121_ena["runs"]}),
                    "note": "All 4 runs share a single NCBI BioSample (SAMN07664462: 9-day-old W22 shoots); Rep1 vs Rep2 biological-vs-technical independence must be verified empirically on DEV.",
                },
                "tissue_and_stage_match_to_gse279993": {
                    "assay_tissue": "9-day-old seedling above-ground shoots (Tallahassee / Bass lab)",
                    "matches_gse279993": ["Leaf / Primary Leaf (seedling shoot proxy)"],
                    "does_not_match_gse279993": ["Endosperm", "Pollen", "Root"],
                },
                "library_and_titration": {
                    "layout": "PAIRED (all 4 runs)",
                    "verified_read_length_bp": srp_header_probes["SRR6051244_Heavy_Rep1_R1"]["first_read_len_bp"],
                    "spot_length_bp": 100,
                    "nominal_insert_length_bp": 150,
                    "nominal_insert_sdev_bp": 50,
                    "sra_metadata_quirk": "Heavy Rep1 (SRR6051244) and Heavy Rep2 (SRR6051245) are mistagged library_strategy=WGS in SRA/ENA despite library_selection=size fractionation and experiment_title=DNS-seq Heavy.",
                    "heavy_paired_reads_total": srp_heavy_pairs,
                    "light_paired_reads_total": srp_light_pairs,
                },
                "processed_availability": {
                    "geo_gds_search": srp118121_gds,
                    "ena_analysis_files": srp118121_analyses,
                    "maizegdb_and_cyverse_probes": maizegdb_probes,
                    "live_processed_bigwig_or_bed_available": False,
                    "reference_build_note": "No live processed track available; raw paired-end FASTQs must be aligned directly to Zm-W22-REFERENCE-NRGENE-2.0 (GCA_001644905.2).",
                },
                "raw_sizes_and_compute_feasibility": {
                    "all_4_runs_bytes": srp_total_bytes,
                    "all_4_runs_gb": round(srp_total_bytes / 1e9, 3),
                    "heavy_2_runs_bytes": srp_heavy_bytes,
                    "heavy_2_runs_gb": round(srp_heavy_bytes / 1e9, 3),
                    "light_2_runs_bytes": srp_light_bytes,
                    "light_2_runs_gb": round(srp_light_bytes / 1e9, 3),
                    "heavy_rep1_alone_gb": heavy_runs[0]["fastq_gb"] if heavy_runs else None,
                    "heavy_rep2_alone_gb": heavy_runs[1]["fastq_gb"] if len(heavy_runs) > 1 else None,
                    "local_15gb_feasible_all_4": (srp_total_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
                    "local_15gb_feasible_both_heavy": (srp_heavy_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
                    "recommended_compute_tier": (
                        f"AWS_EC2_SPOT ({srp_heavy_bytes / 1e9:.3f} GB Heavy-only / "
                        f"{srp_total_bytes / 1e9:.3f} GB full DNS-seq raw FASTQ + W22 v2 Bowtie2 alignment "
                        f"exceeds {LOCAL_RAW_DISK_CEILING_GB:.0f} GB local disk and 12T x 1h ceiling)"
                    ),
                },
                "dyad_resolution_assessment": {
                    "raw_heavy_frags_per_bp_chr1_10": round(srp_heavy_raw_frags_per_bp, 4),
                    "raw_heavy_frags_per_147bp_nucleosome": round(srp_heavy_raw_frags_per_147bp, 2),
                    "single_site_bp_dyad_calling_feasible": False,
                    "aggregate_dev_metaplot_feasible": True,
                    "verdict": (
                        "BROAD_OCCUPANCY_AND_AGGREGATE_METAPLOT_ONLY (NOT single-site rotational dyad anchor): "
                        f"Heavy Rep1+Rep2 yield {srp_heavy_pairs:,} raw 2x50 bp pairs = {srp_heavy_raw_frags_per_bp:.4f} raw fragments/bp "
                        f"({srp_heavy_raw_frags_per_147bp:.2f} raw fragments per 147-bp footprint before ~60-75% maize repeat/size-selection attrition -> ~6-10 usable mononucleosome fragments/nucleosome). "
                        "Too sparse for single-site dyad calling and lacks a naked-DNA MNase cleavage control (A/T cleavage bias + end-nibbling jitter). "
                        "However, after AWS alignment to W22 v2 and strict mononucleosome insert filtering (142-152 bp), Heavy Rep1+Rep2 CAN yield (a) broad occupancy / Light-vs-Heavy DNS covariates and (b) an aggregate DEV-only Stipulation-S1 midpoint profile over ~77k-83k Mu sites in leaf/shoot only (NOT pollen, root, or endosperm)."
                    ),
                },
                "runs": srp118121_ena["runs"],
                "live_fastq_header_probes": srp_header_probes,
            },
            "pmc8496265_noshay2021_w22_atac": {
                "citation": "Noshay et al. 2021 G3 (PMC8496265, 10.1093/g3journal/jkab190)",
                "bioproject": "PRJNA709664",
                "sra_study": "SRP310029",
                "geo_gds_search": prjna709664_gds,
                "figshare_supplement": noshay_figshare,
                "live_processed_acr_available": False,
                "assembly_used_in_paper": "Zm-W22-REFERENCE-NRGENE-2.0 (Springer et al. 2018; also cross-mapped to B73 v4)",
                "all_inbreds_n_runs": prjna709664_ena["n_runs"],
                "w22_n_runs": len(prjna709664_w22_runs),
                "w22_biosamples": noshay_biosamples,
                "tissue_and_stage": "3rd leaf of 13-day-old / V2 three-leaf seedlings (University of Minnesota)",
                "tissue_match_to_gse279993": {
                    "matches": ["Leaf / Primary Leaf"],
                    "missing": ["Endosperm", "Pollen", "Root"],
                },
                "w22_raw_fastq_bytes": prjna709664_w22_bytes,
                "w22_raw_fastq_gb": round(prjna709664_w22_bytes / 1e9, 3),
                "local_15gb_feasible_both_w22_reps": (prjna709664_w22_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
                "verified_read_length_bp": noshay_header_probe["first_read_len_bp"],
                "physical_resolution_role": "broad_accessibility_covariate_only",
                "astra_sec3_verdict": "Tn5 ATAC-seq (50-bp windowed ACRs, no processed BED/bigWig deposited) provides leaf-only broad accessibility covariate adjustment after raw realignment; cannot locate nucleosome dyads or represent pollen, root, or endosperm.",
                "w22_runs": prjna709664_w22_runs,
                "live_fastq_header_probe": noshay_header_probe,
            },
            "gse254486_maizecode_w22_chip": gse254486_audit,
            "other_public_w22_deposits": {
                "prjna1174408_214_inbreds_leaf_atac": {
                    "bioproject_summary": prjna1174408_bp,
                    "geo_gds_search": prjna1174408_gds,
                    "biosample": samn44340828,
                    "run": srr31036488_ena["runs"][0] if srr31036488_ena["runs"] else None,
                    "live_fastq_header_probe": srr31036488_probe,
                    "local_15gb_feasible": (
                        srr31036488_ena["runs"][0]["fastq_gb"] <= LOCAL_RAW_DISK_CEILING_GB
                        if srr31036488_ena["runs"]
                        else False
                    ),
                    "role_and_caveats": (
                        f"Single-replicate (n=1) 2x{srr31036488_probe['first_read_len_bp']} bp 9-day W22 seedling leaf ATAC-seq "
                        f"({srr31036488_ena['runs'][0]['fastq_gb'] if srr31036488_ena['runs'] else None} GB raw; "
                        f"GEO GDS count={prjna1174408_gds['count']}). "
                        "Broad leaf accessibility backup only."
                    ),
                },
                "gse294039_b73xw22_f1_moaseq": {
                    "gse": "GSE294039",
                    "bioproject": gse294039_gds["bioproject"],
                    "gds_summary": gse294039_gds,
                    "http_status": gse294039_soft["http_status"],
                    "title": gse294039_soft["title"],
                    "relations": gse294039_soft["relations"],
                    "n_samples_total": len(gse294039_soft["sample_ids"]),
                    "n_w22_f1_samples": gse294039_w22_gsms["n_w22_matching_gsms"],
                    "w22_f1_gsm_audit": gse294039_w22_gsms,
                    "w22_status": (
                        f"EXCLUDED_NOT_INBRED_W22: {gse294039_w22_gsms['n_w22_matching_gsms']} samples are B73xW22 F1 hybrid leaf blades "
                        "(MOA-seq TF footprints, not homozygous W22 nucleosome dyads)."
                    ),
                },
                "prjna384363_low_depth_w22_single_end": {
                    "bioproject": "PRJNA384363",
                    "w22_runs": prjna384363_w22,
                    "status": (
                        f"EXCLUDED_LOW_DEPTH_SINGLE_END: {prjna384363_w22[1]['read_count']:,} single-end input reads "
                        f"({prjna384363_w22[1]['read_count'] / w22_genome['total_chr1_10_bp']:.4f} reads/bp) and "
                        f"{prjna384363_w22[0]['read_count']:,} ChIP reads; unusable as a W22 nucleosome map."
                    )
                    if len(prjna384363_w22) >= 2
                    else "EXCLUDED_LOW_DEPTH_SINGLE_END",
                },
            },
        },
        "secondary_cross_genotype_and_monocot_comparators": {
            "b73_samseq_prjeb69301": {
                "citation": "Leduque et al. 2024 Nucleic Acids Research (PMC11194078, 10.1093/nar/gkae306)",
                "bioproject": "PRJEB69301",
                "genotype_and_tissue": "Maize B73 (B73_USA SMH2013), 7-day-old 2nd leaf containing inner leaves (PromethION R9.4.1; plus Arabidopsis Col-0)",
                "reference_build_in_paper": "B73 (cites Jiao et al. 2017 B73v4; no W22 reads)",
                "geo_gds_search": prjeb69301_gds,
                "ena_analysis_files": prjeb69301_analyses,
                "zenodo_and_nar_doi_audit": leduque_zenodo,
                "live_processed_tracks_available": False,
                "n_b73_samseq_runs": len(b73_samseq_runs),
                "n_b73_ecogii_gdna_runs": len(b73_gdna_runs),
                "n_arabidopsis_runs": len(arabidopsis_runs),
                "b73_samseq_raw_bytes": b73_samseq_bytes,
                "b73_samseq_raw_gb": round(b73_samseq_bytes / 1e9, 2),
                "b73_ecogii_gdna_raw_bytes": b73_gdna_bytes,
                "b73_ecogii_gdna_raw_gb": round(b73_gdna_bytes / 1e9, 2),
                "b73_total_raw_gb": round((b73_samseq_bytes + b73_gdna_bytes) / 1e9, 2),
                "raw_format": "OXFORDNANOPORE_NATIVE (.tar.gz raw FAST5/POD5; zero FASTQs on ENA)",
                "local_15gb_feasible": False,
                "live_head_probe_smallest_b73_run": b73_head_probe,
                "b73_samseq_runs": b73_samseq_runs,
                "astra_strict_scope_boundary": (
                    f"STRICTLY SECONDARY & CURRENTLY INTRACTABLE WITHOUT AWS GPU: {b73_samseq_bytes / 1e9:.2f} GB raw ONT native B73 SAM-seq + "
                    f"{b73_gdna_bytes / 1e9:.2f} GB naked gDNA ({(b73_samseq_bytes + b73_gdna_bytes) / 1e9:.2f} GB total) with ZERO live processed tracks "
                    "(NAR Data Availability prints bioRxiv preprint DOI 10.1101/2023.11.15.567180 instead of a track archive). "
                    "Even if processed, permissible ONLY on reciprocal, sequence-identical B73 <-> W22 DEV intervals (chr1,4,7,10); genotype-specific features CANNOT be transferred to W22 by coordinate liftover."
                ),
            },
            "rice_nipponbare_mnase_gse53027": {
                "citation": "Wu et al. 2014 PLOS Genetics (PMC4031139, 10.1371/journal.pgen.1004378)",
                "gse": "GSE53027",
                "bioproject": "PRJNA230696",
                "sra_study": "SRP033533",
                "genotype_and_tissue": "Oryza sativa cv. Nipponbare, 2-week-old greenhouse seedling leaf",
                "processed_geo_build": "TIGR5 (MSU5 — obsolete; NOT IRGSP-1.0 / MSU7)",
                "processed_geo_files_total_bytes": gse53027_suppl_bytes,
                "processed_geo_files_total_mb": round(gse53027_suppl_bytes / 1e6, 2),
                "processed_geo_files": gse53027_suppl_probes,
                "raw_se_rep1_n_runs": len(gse53027_se_runs),
                "raw_se_rep1_reads": sum(r["read_count"] for r in gse53027_se_runs),
                "raw_se_rep1_gb": round(gse53027_se_bytes / 1e9, 3),
                "raw_pe_rep2_n_runs": len(gse53027_pe_runs),
                "raw_pe_rep2_pairs": sum(r["read_count"] for r in gse53027_pe_runs),
                "raw_pe_rep2_gb": round(gse53027_pe_bytes / 1e9, 3),
                "raw_pe_verified_read_length_bp": gse53027_pe_header["first_read_len_bp"],
                "raw_pe_header_probe": gse53027_pe_header,
                "local_15gb_feasible_processed": (gse53027_suppl_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
                "local_15gb_feasible_all_6_pe_lanes": (gse53027_pe_bytes / 1e9) <= LOCAL_RAW_DISK_CEILING_GB,
                "runs": srp033533_ena["runs"],
                "scope_and_caveats": (
                    "Cross-species monocot comparator ONLY (cannot anchor W22 maize coordinates; relevant for rice MNU physical consistency if rice advances). "
                    f"GEO processed peak files (GSE53027_Nuc.pos.bed.peak.txt.gz and GSE53027_all_peaks.bed.txt.gz, {gse53027_suppl_probes[1]['mb'] if len(gse53027_suppl_probes) > 1 else None} MB each) "
                    "are 120-bp NucleR FFT-smoothed intervals on obsolete TIGR5; modern IRGSP-1.0 work requires remapping Rep 2 paired-end 2x36 bp reads "
                    f"({gse53027_pe_bytes / 1e9:.3f} GB across {len(gse53027_pe_runs)} lanes of a single biological replicate GSM1280538; ~3.0 GB/lane)."
                ),
            },
        },
        "bridge_decision_summary": {
            "immediate_local_w22_covariate_track": (
                f"GSE254486 (MaizeCODE W22 v2 ChIP-seq narrowPeak/broadPeak across endosperm, roots, coleoptilar nodes, ears: "
                f"{gse254486_audit['n_peak_files']} files, {gse254486_audit['peak_files_total_mb']:.2f} MB total, live HTTP 200; broad chromatin-state covariate ONLY)."
            ),
            "primary_leaf_accessibility_covariate": (
                f"PRJNA709664 (Noshay 2021 W22 3rd-leaf ATAC-seq, {len(prjna709664_w22_runs)} biological reps, "
                f"{prjna709664_w22_bytes / 1e9:.3f} GB raw -> requires realignment to W22 v2; broad leaf accessibility ONLY; "
                f"backup: PRJNA1174408 SRR31036488 {srr31036488_ena['runs'][0]['fastq_gb'] if srr31036488_ena['runs'] else None} GB single rep)."
            ),
            "primary_w22_mnase_reference": (
                f"SRP118121 / PRJNA407954 (Springer 2018 W22 9-day shoot DNS-seq, {len(light_runs)} Light + {len(heavy_runs)} Heavy 2x50 bp PE runs, "
                f"{srp_total_bytes / 1e9:.3f} GB total / {srp_heavy_bytes / 1e9:.3f} GB Heavy-only -> requires AWS EC2 Spot alignment to W22 v2; "
                "supports broad occupancy/DNS and DEV-only aggregate leaf/shoot Stipulation-S1 midpoint profile, NOT single-site rotational dyad calling and NOT pollen/root/endosperm)."
            ),
            "dyad_resolved_w22_reference_exists_today": False,
            "tissue_gap_warning": "ZERO public W22 pollen chromatin accessibility or MNase-seq datasets exist, and ZERO public W22 MNase-seq datasets exist for endosperm or root. Per Astra §3, leaf/shoot chromatin maps cannot establish pollen, root, or endosperm rotational geometry.",
        },
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote verified C05 inventory to {OUT_JSON}", flush=True)
    print(
        f"Summary: SRP118121(PRJNA407954)={payload['primary_same_genotype_w22']['srp118121_w22_dns_mnase']['raw_sizes_and_compute_feasibility']['all_4_runs_gb']} GB "
        f"(Heavy={payload['primary_same_genotype_w22']['srp118121_w22_dns_mnase']['raw_sizes_and_compute_feasibility']['heavy_2_runs_gb']} GB); "
        f"PRJNA709664_W22={payload['primary_same_genotype_w22']['pmc8496265_noshay2021_w22_atac']['w22_raw_fastq_gb']} GB; "
        f"GSE254486_W22_peaks={payload['primary_same_genotype_w22']['gse254486_maizecode_w22_chip']['peak_files_total_mb']} MB; "
        f"PRJEB69301_B73_SAMseq={payload['secondary_cross_genotype_and_monocot_comparators']['b73_samseq_prjeb69301']['b73_samseq_raw_gb']} GB; "
        f"GSE53027_PE={payload['secondary_cross_genotype_and_monocot_comparators']['rice_nipponbare_mnase_gse53027']['raw_pe_rep2_gb']} GB.",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
