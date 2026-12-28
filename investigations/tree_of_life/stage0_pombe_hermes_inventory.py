"""Stage-0 Provenance, Schema, Junction & Effective-Support Audit for C06 (S. pombe Hermes vs Naked DNA).

Strictly 1 thread, metadata / HTTP header / tiny reference-annotation & 512-KB FASTQ-range inspection
ONLY (< 200 MB new disk, ZERO 10.3 bp phase outcome calculations, ZERO `assert` statements so every
guard stays active under `python3 -O`).

Audits:
  1. Live accessions, file sizes, replicate structure, read-length/platform asymmetry, and junction
     conventions for Guo et al. 2013 (PMC3781984 / SRA043841 -> SRP007662; catches wrong alias
     SRP007452) and Hickey et al. 2015 (PMC4649660 / PRJNA279274 -> SRP056486; catches wrong alias
     SRP056345), plus Chatterjee et al. 2014 (SRA044888 -> SRP007761).
  2. Reference assembly parity between local ASM294v2 (`tol_calibration_refs/spombe_h4s47c_gse46975`),
     GSE46975 (`PomBase v16.28`), and Guo 2013 (`Sanger Feb 2011`), plus exact prior-exposure boundary
     verification across repo lock/calibration/archive files.
  3. Exact non-overlapping 500-bp tile counts, exact canonical k=50 & k=40 mappability, PomBase
     FYPOviability essential-ORF / coding-ORF / repeat masking, nTnnnnAn candidate density, 3-way
     single-axis split capacity on the 12.57 Mb nuclear genome, and W5.2 (`GSE21960` / `GSE22211`)
     gating metadata.

Outputs:
  - `results/tol_stage0_pombe_hermes.json`
"""
from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import gzip
import hashlib
import json
import math
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))

import tol_guard as tg

OUT_JSON = REPO_ROOT / "results" / "tol_stage0_pombe_hermes.json"
EXT_ROOT = Path("/home/oliver/data/weft_phase_ext")
LOCAL_REF_DIR = EXT_ROOT / "tol_calibration_refs" / "spombe_h4s47c_gse46975"
STAGE0_DIR = EXT_ROOT / "tol_stage0" / "pombe_hermes"

UA = "Mozilla/5.0 (X11; Linux x86_64) weft-phase-stage0/1.0"
MAX_NEW_DISK_BYTES = 200_000_000  # 200 MB hard budget

NUC_CHROMS = ("NC_003424.3", "NC_003423.3", "NC_003421.2")
CHROM_LABELS = {
    "NC_003424.3": "I",
    "NC_003423.3": "II",
    "NC_003421.2": "III",
    "NC_001326.1": "MT",
}
GSM_CHROM_TO_REFSEQ = {
    "chr1": "NC_003424.3",
    "chr2": "NC_003423.3",
    "chr3": "NC_003421.2",
}

GFF_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/945/"
    "GCF_000002945.1_ASM294v2/GCF_000002945.1_ASM294v2_genomic.gff.gz"
)
FYPO_URL = "https://www.pombase.org/data/annotations/Phenotype_annotations/FYPOviability.tsv"

_RC_TABLE = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _revcomp(seq: str) -> str:
    return seq.translate(_RC_TABLE)[::-1]


def _http_get(url: str, timeout: int = 40, max_bytes: int | None = None) -> tuple[int, dict[str, str], bytes, float]:
    headers = {"User-Agent": UA}
    if max_bytes is not None:
        headers["Range"] = f"bytes=0-{max_bytes - 1}"
    req = urllib.request.Request(url, headers=headers)
    t0 = time.monotonic()
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = resp.read() if max_bytes is None else resp.read(max_bytes)
            hdrs = {k.lower(): v for k, v in resp.headers.items()}
            status = int(resp.status)
    except urllib.error.HTTPError as exc:
        dt = max(time.monotonic() - t0, 1e-6)
        return int(exc.code), {k.lower(): v for k, v in exc.headers.items()}, exc.read()[:1024], dt
    dt = max(time.monotonic() - t0, 1e-6)
    return status, hdrs, data, dt


def _http_head(url: str, timeout: int = 25) -> dict[str, Any]:
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return {
                "url": url,
                "ok": True,
                "status": int(resp.status),
                "content_length_bytes": int(cl) if cl and cl.isdigit() else None,
                "content_type": resp.headers.get("Content-Type"),
            }
    except Exception as exc:
        return {"url": url, "ok": False, "error": f"{type(exc).__name__}: {exc}"}


def _stage_small_file(url: str, dest: Path, max_allowed_bytes: int = 20_000_000) -> dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        sz = dest.stat().st_size
        if sz > max_allowed_bytes:
            raise RuntimeError(f"Staged file {dest} exceeds size cap ({sz} > {max_allowed_bytes})")
        return {
            "url": url,
            "path": str(dest),
            "reused": True,
            "bytes": sz,
            "sha256": tg.sha256_file(dest),
        }
    head = _http_head(url)
    cl = head.get("content_length_bytes")
    if cl is not None and cl > max_allowed_bytes:
        raise RuntimeError(f"Remote file {url} exceeds size cap ({cl} > {max_allowed_bytes})")
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    t0 = time.monotonic()
    h = hashlib.sha256()
    n_bytes = 0
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(req, timeout=60) as resp, tmp.open("wb") as fh:
        while True:
            chunk = resp.read(1 << 18)
            if not chunk:
                break
            n_bytes += len(chunk)
            if n_bytes > max_allowed_bytes:
                tmp.unlink(missing_ok=True)
                raise RuntimeError(f"Download of {url} exceeded cap {max_allowed_bytes} bytes")
            fh.write(chunk)
            h.update(chunk)
    dt = max(time.monotonic() - t0, 1e-6)
    tmp.replace(dest)
    return {
        "url": url,
        "path": str(dest),
        "reused": False,
        "bytes": n_bytes,
        "elapsed_sec": round(dt, 3),
        "mb_per_sec": round((n_bytes / 1e6) / dt, 3),
        "sha256": h.hexdigest(),
    }


def _query_ena_study(acc: str) -> dict[str, Any]:
    fields = (
        "study_accession,secondary_study_accession,sample_accession,experiment_accession,"
        "run_accession,experiment_title,library_strategy,library_layout,instrument_model,"
        "read_count,base_count,fastq_bytes,fastq_ftp"
    )
    url = (
        f"https://www.ebi.ac.uk/ena/portal/api/filereport?"
        f"accession={urllib.parse.quote(acc)}&result=read_run&fields={fields}&format=json"
    )
    status, _, body, dt = _http_get(url, timeout=40)
    if status != 200:
        return {"query_accession": acc, "ok": False, "status": status}
    rows = json.loads(body.decode("utf-8"))
    total_bytes = 0
    runs_out = []
    for row in rows:
        fbytes_str = str(row.get("fastq_bytes", "")).strip()
        parts = [int(x) for x in fbytes_str.split(";") if x.isdigit()]
        rbytes = sum(parts)
        total_bytes += rbytes
        rc = int(row["read_count"]) if str(row.get("read_count", "")).isdigit() else None
        bc = int(row["base_count"]) if str(row.get("base_count", "")).isdigit() else None
        mean_rl = round(bc / rc, 2) if (rc and bc and rc > 0) else None
        runs_out.append(
            {
                "run_accession": row.get("run_accession"),
                "experiment_accession": row.get("experiment_accession"),
                "study_accession": row.get("study_accession"),
                "secondary_study_accession": row.get("secondary_study_accession"),
                "sample_accession": row.get("sample_accession"),
                "experiment_title": row.get("experiment_title"),
                "library_strategy": row.get("library_strategy"),
                "library_layout": row.get("library_layout"),
                "instrument_model": row.get("instrument_model"),
                "read_count": rc,
                "base_count": bc,
                "mean_read_len_nt": mean_rl,
                "fastq_bytes": rbytes,
                "fastq_gb_decimal": round(rbytes / 1e9, 4),
                "fastq_ftp": row.get("fastq_ftp"),
            }
        )
    return {
        "query_accession": acc,
        "ok": True,
        "elapsed_sec": round(dt, 3),
        "n_runs": len(runs_out),
        "total_fastq_bytes": total_bytes,
        "total_fastq_gb_decimal": round(total_bytes / 1e9, 4),
        "fits_15gb_local_ceiling": total_bytes <= 15_000_000_000,
        "runs": runs_out,
    }


def _http_get_retry(
    url: str,
    timeout: int = 40,
    max_bytes: int | None = None,
    retries: int = 4,
    base_delay: float = 1.0,
) -> tuple[int, dict[str, str], bytes, float]:
    """Polite exponential backoff for NCBI E-utilities/GEO HTTP 429/5xx (never used on PMC web)."""
    status, hdrs, body, dt = -1, {}, b"", 0.0
    for attempt in range(retries + 1):
        status, hdrs, body, dt = _http_get(url, timeout=timeout, max_bytes=max_bytes)
        if status in (200, 206):
            return status, hdrs, body, dt
        if status in (429, 500, 502, 503, 504) and attempt < retries:
            time.sleep(base_delay * (2**attempt))
            continue
        return status, hdrs, body, dt
    return status, hdrs, body, dt


def _query_geo_gds_count(term: str) -> dict[str, Any]:
    q = urllib.parse.quote(term)
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds&term={q}&retmode=json"
    time.sleep(0.5)
    status, _, body, _ = _http_get_retry(url, timeout=30, retries=4, base_delay=1.2)
    if status != 200:
        return {"term": term, "ok": False, "status": status}
    obj = json.loads(body.decode("utf-8"))
    esr = obj.get("esearchresult", {})
    return {
        "term": term,
        "ok": True,
        "count": int(esr.get("count", 0)),
        "idlist": esr.get("idlist", []),
    }


def _audit_pmc_article(pmcid: str, doi: str, sample_bin_suffix: str) -> dict[str, Any]:
    """Deterministic NCBI E-utilities PMC XML check + single passive PMC web/supplement access check (zero bypass)."""
    # 1. Official NCBI E-utilities PMC XML (always open, deterministic; polite retry on 429)
    time.sleep(0.5)
    eutils_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={pmcid}&retmode=xml"
    st_e, _, body_e, dt_e = _http_get_retry(eutils_url, timeout=40, retries=4, base_delay=1.2)
    xml_e = body_e.decode("utf-8", errors="replace") if st_e == 200 else ""
    xml_txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml_e)).strip()
    xml_accs = sorted(
        set(re.findall(r"\b(?:GSE\d+|GSM\d+|SRA\d+(?:\.\d+)?|SRP\d+|SRX\d+|SRR\d+|PRJNA\d+)\b", xml_e))
    )
    xml_supp_urls = sorted(
        set(u for u in re.findall(r"https?://[^\s<>\"']+", xml_e) if "suppl" in u.lower() or "genetics.org" in u.lower())
    )

    # 2. Single passive check of PMC HTML & supplement bin endpoint (zero retries, zero CAPTCHA bypass)
    web_url = f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/"
    time.sleep(0.5)
    status, hdrs_w, body, dt_w = _http_get(web_url, timeout=45)
    html = body.decode("utf-8", errors="replace")
    web_gated = (
        status != 200
        or len(html) < 30_000
        or ("RecaptchaChallengePageUi" in html)
        or ("/recaptcha/" in html)
        or ("challenge" in html[:4096].lower() and "articles" not in html[:4096].lower())
    )

    out: dict[str, Any] = {
        "pmcid": pmcid,
        "doi": doi,
        "eutils_pmc_xml": {
            "url": eutils_url,
            "ok": st_e == 200,
            "http_status": st_e,
            "elapsed_sec": round(dt_e, 3),
            "xml_bytes": len(body_e),
            "accessions_in_xml": xml_accs,
            "supp_urls_in_xml": xml_supp_urls,
            "full_text_restricted_to_abstract_in_eutils": len(body_e) < 25_000,
            "abstract_mentions_in_vitro": "in vitro" in xml_txt.lower(),
            "abstract_mentions_nucleosome": "nucleosome" in xml_txt.lower(),
            "abstract_mentions_Sap1": "sap1" in xml_txt.lower(),
        },
        "pmc_web_access": {
            "url": web_url,
            "http_status": status,
            "elapsed_sec": round(dt_w, 3),
            "response_bytes": len(body),
            "content_type": hdrs_w.get("content-type"),
            "gated_by_anti_bot_or_recaptcha": web_gated,
            "bypass_attempted": False,
        },
    }

    if not web_gated:
        num_id = pmcid.replace("PMC", "")
        bin_links = sorted(set(re.findall(rf'/articles/instance/{num_id}/bin/[^"\'>\s]+', html)))
        sample_link = next((x for x in bin_links if x.endswith(sample_bin_suffix)), bin_links[0] if bin_links else None)
        bin_access: dict[str, Any] = {"tested_path": sample_link}
        if sample_link:
            time.sleep(0.4)
            st_b, hdrs_b, body_b, _ = _http_get("https://pmc.ncbi.nlm.nih.gov" + sample_link, timeout=25, max_bytes=16384)
            snippet = body_b.decode("utf-8", errors="replace")
            ct = hdrs_b.get("content-type", "")
            expects_non_html = not sample_link.lower().endswith(".html")
            is_recaptcha = ("recaptcha" in snippet.lower()) or ("RecaptchaChallengePageUi" in snippet)
            is_html_gate = is_recaptcha or (expects_non_html and ct.lower().startswith("text/html"))
            bin_access.update(
                {
                    "http_status": st_b,
                    "content_type": ct,
                    "gated_by_recaptcha": is_recaptcha,
                    "gated_by_html_challenge": is_html_gate,
                    "bypass_attempted": False,
                    "note": (
                        "PMC /bin/ supplement endpoint returned an HTML/reCAPTCHA challenge page instead of the raw "
                        "supplement file to scripted HTTP; not bypassed. Use open ENA raw FASTQ endpoints (<=15 GB) "
                        "or manual browser download."
                        if is_html_gate
                        else "Accessible directly."
                    ),
                }
            )
        txt = re.sub(r"<script.*?</script>|<style.*?</style>", " ", html, flags=re.S)
        txt = re.sub(r"<[^>]+>", " ", txt)
        txt = re.sub(r"\s+", " ", txt)
        out["pmc_web_access"]["n_bin_links"] = len(bin_links)
        out["pmc_web_access"]["bin_filenames"] = [p.rsplit("/", 1)[-1] for p in bin_links]
        out["pmc_web_access"]["supplement_endpoint_access"] = bin_access
        out["pmc_web_access"]["text_checks"] = {
            "mentions_SRA043841": "SRA043841" in txt,
            "mentions_PRJNA279274": "PRJNA279274" in txt,
            "mentions_Sanger_Feb_2011": ("Sanger Center, February 2011" in txt) or ("February 2011" in txt),
            "mentions_nTnnnnAn": "nTnnnnAn" in txt,
            "mentions_360513_in_vivo": "360,513" in txt,
            "mentions_1362743_in_vitro": "1,362,743" in txt,
            "mentions_duplicate_collapse_same_coord_orient": "same insertion coordinate and the same orientation" in txt,
            "mentions_10bp_sine_wave": ("10-bp" in txt and "sine" in txt.lower()),
            "mentions_three_independent_cultures": "three independent cultures" in txt.lower(),
            "mentions_1086402_sap1_plus": "1,086,402" in txt,
            "mentions_512312_sap1_1": "512,312" in txt,
        }
    else:
        out["pmc_web_access"]["note"] = (
            "PMC web HTML endpoint returned an anti-bot/challenge interstitial to scripted HTTP; not bypassed. "
            "Use open NCBI E-utilities + ENA raw FASTQ endpoints (<=15 GB) or manual browser download for Genetics supplements."
        )
    return out


def _load_asm294v2_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, str] = {}
    cur: str | None = None
    chunks: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(chunks).upper()
                cur = ln[1:].strip().split()[0]
                chunks = []
            else:
                s = ln.strip()
                if s:
                    chunks.append(s)
    if cur is not None:
        seqs[cur] = "".join(chunks).upper()
    return seqs


def _parse_assembly_report(path: Path) -> dict[str, Any]:
    meta: dict[str, str] = {}
    rows: list[dict[str, Any]] = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("#"):
            m = re.match(r"^#\s*([^:]+):\s*(.+)$", ln)
            if m:
                meta[m.group(1).strip()] = m.group(2).strip()
            continue
        ps = ln.split("\t")
        if len(ps) >= 9:
            rows.append(
                {
                    "sequence_name": ps[0],
                    "sequence_role": ps[1],
                    "assigned_molecule": ps[2],
                    "genbank_accn": ps[4],
                    "refseq_accn": ps[6],
                    "assembly_unit": ps[7],
                    "sequence_length": int(ps[8]),
                }
            )
    return {"header_metadata": meta, "sequences": rows}


def _probe_hermes_fastq_junctions(
    label: str,
    ftp_rel: str,
    seqs: dict[str, str],
    rc_seqs: dict[str, str],
    range_bytes: int = 524_288,
    max_align_reads: int = 300,
) -> dict[str, Any]:
    """Inspect a 512 KB HTTP Range slice of raw Hermes FASTQ to verify TIR offset & 8-bp TSD parity.

    Strictly coordinate/motif verification on the 8-bp TSD (`nTnnnnAn`) ONLY — ZERO flanking
    periodicity or 10.3 bp phase calculations.
    """
    urls = [f"http://{ftp_rel}", f"https://{ftp_rel}"]
    last_err = None
    data = b""
    hdrs: dict[str, str] = {}
    dt = 0.0
    used_url = urls[0]
    for u in urls:
        try:
            st, hdrs, data, dt = _http_get(u, timeout=60, max_bytes=range_bytes)
            if st in (200, 206) and len(data) > 0:
                used_url = u
                break
            last_err = f"HTTP {st}"
        except Exception as exc:
            last_err = f"{type(exc).__name__}: {exc}"
    if not data:
        return {"label": label, "ok": False, "error": last_err}

    total_bytes = None
    cr = hdrs.get("content-range", "")
    m_cr = re.search(r"/(\d+)$", cr)
    if m_cr:
        total_bytes = int(m_cr.group(1))

    dec = zlib.decompressobj(16 + zlib.MAX_WBITS)
    txt = dec.decompress(data).decode("utf-8", errors="replace")
    lines = txt.splitlines()
    reads: list[str] = []
    for i in range(0, len(lines) - 3, 4):
        if lines[i].startswith("@") and i + 1 < len(lines):
            s = lines[i + 1].strip().upper()
            if s:
                reads.append(s)

    read_len_dist = Counter(len(r) for r in reads)
    anchor_offsets = Counter()
    prefix_10 = Counter(r[:10] for r in reads)
    trimmed: list[str] = []
    for r in reads:
        idx = r.find("TTCTCTG")
        if idx != -1:
            end_tir = idx + 7
            anchor_offsets[end_tir] += 1
            trimmed.append(r[end_tir:])

    # Align first `max_align_reads` clean 25-bp post-TIR sequences uniquely to nuclear ASM294v2
    plus_tsds: list[str] = []
    minus_tsds_plus_strand: list[str] = []
    unmapped_or_multi = 0
    tested = 0
    for g in trimmed:
        if len(g) < 25 or "N" in g[:25]:
            continue
        if tested >= max_align_reads:
            break
        tested += 1
        q = g[:25]
        hits: list[tuple[str, str, int]] = []
        for c in NUC_CHROMS:
            p = seqs[c].find(q)
            if p != -1:
                # Check for second occurrence on same strand
                if seqs[c].find(q, p + 1) != -1:
                    hits.append((c, "+", p))
                    hits.append((c, "+", p + 1))
                else:
                    hits.append((c, "+", p))
            pr = rc_seqs[c].find(q)
            if pr != -1:
                L = len(seqs[c])
                pos_5p_on_plus = L - 1 - pr
                if rc_seqs[c].find(q, pr + 1) != -1:
                    hits.append((c, "-", pos_5p_on_plus))
                    hits.append((c, "-", pos_5p_on_plus - 1))
                else:
                    hits.append((c, "-", pos_5p_on_plus))
        if len(hits) == 1:
            c, strand, p0 = hits[0]
            if strand == "+":
                if p0 + 8 <= len(seqs[c]):
                    plus_tsds.append(seqs[c][p0 : p0 + 8])
            else:
                if p0 >= 7:
                    minus_tsds_plus_strand.append(seqs[c][p0 - 7 : p0 + 1])
        else:
            unmapped_or_multi += 1

    def _tsd_summary(arr: list[str]) -> dict[str, Any]:
        n = len(arr)
        if n == 0:
            return {"n": 0}
        n_motif = sum(1 for x in arr if x[1] == "T" and x[6] == "A")
        return {
            "n_unique_mapped": n,
            "n_nTnnnnAn": n_motif,
            "frac_nTnnnnAn": round(n_motif / n, 4),
            "pos0_7_T_frac": [round(sum(1 for x in arr if x[i] == "T") / n, 4) for i in range(8)],
            "pos0_7_A_frac": [round(sum(1 for x in arr if x[i] == "A") / n, 4) for i in range(8)],
        }

    modal_offset = anchor_offsets.most_common(1)[0][0] if anchor_offsets else None
    modal_rlen = read_len_dist.most_common(1)[0][0] if read_len_dist else None
    return {
        "label": label,
        "ok": True,
        "url_probed": used_url,
        "range_bytes_probed": len(data),
        "total_remote_bytes": total_bytes,
        "elapsed_sec": round(dt, 3),
        "probe_mb_per_sec": round((len(data) / 1e6) / dt, 4),
        "n_reads_parsed": len(reads),
        "read_length_distribution": {str(k): v for k, v in read_len_dist.most_common(5)},
        "top_10nt_prefixes": prefix_10.most_common(4),
        "hermes_L_end_TTCTCTG_end_offset_counts": {str(k): v for k, v in anchor_offsets.most_common(5)},
        "n_reads_matching_TTCTCTG": len(trimmed),
        "frac_reads_matching_TTCTCTG": round(len(trimmed) / max(len(reads), 1), 4),
        "modal_tir_trim_nt": modal_offset,
        "modal_post_tir_genomic_nt": (modal_rlen - modal_offset) if (modal_rlen and modal_offset) else None,
        "asm294v2_exact25bp_alignment_sample": {
            "n_tested": tested,
            "n_unique_mapped_plus": len(plus_tsds),
            "n_unique_mapped_minus": len(minus_tsds_plus_strand),
            "n_unmapped_or_multi": unmapped_or_multi,
            "frac_unique_mapped": round((len(plus_tsds) + len(minus_tsds_plus_strand)) / max(tested, 1), 4),
            "plus_strand_tsd_0to7": _tsd_summary(plus_tsds),
            "minus_strand_tsd_on_plus_ref_0to7": _tsd_summary(minus_tsds_plus_strand),
        },
    }


def _audit_local_gse46975(align_path: Path, asm_lengths: dict[str, int], max_lines: int = 500_000) -> dict[str, Any]:
    """Schema/coordinate-range audit of local GSM1142337_Spombe_Exp1_alignment.txt.gz (ZERO phase scoring)."""
    chrom_counts: Counter[str] = Counter()
    strand_counts: Counter[str] = Counter()
    min_coord: dict[str, int] = {}
    max_coord: dict[str, int] = {}
    n_lines = 0
    sample_rows: list[str] = []
    with gzip.open(align_path, "rt", encoding="ascii", errors="ignore") as fh:
        for ln in fh:
            n_lines += 1
            if n_lines <= 4:
                sample_rows.append(ln.strip())
            ps = ln.split()
            if len(ps) < 5:
                continue
            ch = ps[1]
            chrom_counts[ch] += 1
            strand_counts[ps[2]] += 1
            st, en = int(ps[3]), int(ps[4])
            if ch not in min_coord or st < min_coord[ch]:
                min_coord[ch] = st
            if ch not in max_coord or en > max_coord[ch]:
                max_coord[ch] = en
            if n_lines >= max_lines:
                break

    bounds_ok = {}
    for ch, mx in max_coord.items():
        ref_id = GSM_CHROM_TO_REFSEQ.get(ch)
        ref_len = asm_lengths.get(ref_id) if ref_id else None
        bounds_ok[ch] = {
            "mapped_refseq": ref_id,
            "asm294v2_len": ref_len,
            "sample_min_coord": min_coord[ch],
            "sample_max_coord": mx,
            "within_asm294v2_bounds": (ref_len is not None and mx <= ref_len),
        }

    # Fetch GSE46975 + GSM1142337/GSM1142338 GEO SOFT metadata (with polite retry on 429/5xx)
    geo_meta: dict[str, Any] = {}
    for acc in ("GSE46975", "GSM1142337", "GSM1142338"):
        time.sleep(0.4)
        st, _, body, _ = _http_get_retry(
            f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full",
            timeout=30,
            retries=4,
            base_delay=1.0,
        )
        if st == 200:
            txt = body.decode("utf-8", errors="replace")
            info: dict[str, list[str]] = defaultdict(list)
            for ln in txt.splitlines():
                if ln.startswith("!") and " = " in ln:
                    k, v = ln.split(" = ", 1)
                    if k in (
                        "!Series_title",
                        "!Series_sample_id",
                        "!Series_supplementary_file",
                        "!Series_relation",
                        "!Sample_title",
                        "!Sample_characteristics_ch1",
                        "!Sample_data_processing",
                        "!Sample_supplementary_file_1",
                    ):
                        info[k].append(v.strip())
            geo_meta[acc] = dict(info)
        else:
            geo_meta[acc] = {"ok": False, "http_status": st}

    return {
        "local_alignment_file": str(align_path),
        "bytes": align_path.stat().st_size,
        "sha256": tg.sha256_file(align_path),
        "lines_sampled_for_schema": n_lines,
        "sample_rows": sample_rows,
        "chrom_counts_in_sample": dict(chrom_counts),
        "strand_counts_in_sample": dict(strand_counts),
        "coordinate_bounds_vs_asm294v2": bounds_ok,
        "geo_metadata": geo_meta,
    }


def _audit_prior_exposure() -> dict[str, Any]:
    """Programmatically inspect repo lock, Cal C1 script, and archived Rotational Origin outputs."""
    tol_lock = json.loads((HERE / "TOL_STAGE0_LOCK.json").read_text(encoding="utf-8"))
    cal_c1_src = (HERE / "cal_c1_yeast_trna.py").read_text(encoding="utf-8")
    cal_c1_touches_spombe = any(
        tok in cal_c1_src for tok in ("spombe", "ASM294v2", "GSE46975", "GSM1142337", "NC_003424")
    )
    cal_c1_touches_scer = ("scer_R64" in cal_c1_src) and ("GSE97290" in cal_c1_src)

    rot_exp_path = REPO_ROOT / "results" / "archive" / "rotational_origin" / "origin_stage0_exposure_audit.json"
    rot_cal_path = REPO_ROOT / "results" / "archive" / "rotational_origin" / "origin_stage1_physical_calibration.json"
    rot_exp_entry = None
    if rot_exp_path.is_file():
        rot_exp_entry = json.loads(rot_exp_path.read_text(encoding="utf-8")).get("species", {}).get("schizosaccharomyces_pombe")
        if rot_exp_entry is None:
            # Scan nested dicts for schizosaccharomyces_pombe
            raw_obj = json.loads(rot_exp_path.read_text(encoding="utf-8"))
            for v in raw_obj.values():
                if isinstance(v, dict) and "schizosaccharomyces_pombe" in v:
                    rot_exp_entry = v["schizosaccharomyces_pombe"]
                    break

    rot_cal_spombe = None
    if rot_cal_path.is_file():
        raw_cal = json.loads(rot_cal_path.read_text(encoding="utf-8"))
        for item in raw_cal.get("maps", raw_cal.get("results", [])):
            if isinstance(item, dict) and item.get("name") == "Spombe_GSE46975_H4S47C":
                rot_cal_spombe = {
                    "name": item.get("name"),
                    "assay": item.get("assay"),
                    "n_valid_dyads": item.get("n_valid_dyads"),
                    "verified_wwss_offset_bp": item.get("verified_wwss_offset_bp"),
                    "A_bg_R_nb_63pt": item.get("unseen_cv_masked_flank", {}).get("A_bg_R_nb_63pt"),
                    "cv_t": item.get("unseen_cv_masked_flank", {}).get("cv_t"),
                    "passed_unseen_direction": item.get("unseen_cv_masked_flank", {}).get("passed_unseen_direction"),
                }
                break

    # Verify zero prior Hermes / Tf1 insertion files exist anywhere in repo results/ or investigations/
    prior_hermes_hits = []
    for base in (REPO_ROOT / "investigations", REPO_ROOT / "results"):
        for p in base.rglob("*"):
            if p.is_file() and p.name not in ("stage0_pombe_hermes_inventory.py", "tol_stage0_pombe_hermes.json"):
                low = p.name.lower()
                if any(k in low for k in ("hermes", "tf1", "sra043841", "prjna279274")):
                    prior_hermes_hits.append(str(p.relative_to(REPO_ROOT)))

    return {
        "tol_stage0_lock_cal_c1_species": tol_lock.get("tracks", {}).get("cal_c1_trna", {}).get("species"),
        "tol_stage0_lock_cal_c1_status": tol_lock.get("tracks", {}).get("cal_c1_trna", {}).get("status"),
        "cal_c1_script_actually_analyzed_scer_only": cal_c1_touches_scer and (not cal_c1_touches_spombe),
        "cal_c1_script_references_spombe": cal_c1_touches_spombe,
        "rotational_origin_stage0_pre_exposure_record": rot_exp_entry,
        "rotational_origin_pass29_exposed_spombe_dyad_calibration": rot_cal_spombe,
        "prior_spombe_hermes_or_tf1_outcome_files_in_repo": prior_hermes_hits,
        "exact_exposure_boundaries": {
            "exposed_assets": [
                "ASM294v2 nuclear FASTA (all 3 chromosomes I, II, III)",
                "GSE46975 GSM1142337 (H4S47C Exp1 paired-end alignments; 24,999 dyads evaluated across all 3 chromosomes in retired Rotational Origin Pass 29 physical calibration, with in-sample -1 bp shift check)",
            ],
            "unexposed_assets": [
                "GSE46975 GSM1142338 (H4S47C Exp2; never staged or read)",
                "S. pombe tRNA flanking calibration (staged under cal_c1_trna in TOL_STAGE0_LOCK.json, but cal_c1_yeast_trna.py ran strictly on S. cerevisiae R64 + GSE97290)",
                "All S. pombe transposon insertion cohorts: Guo 2013 Hermes (SRA043841), Chatterjee 2014 Tf1 (SRA044888), Hickey 2015 Tf1 (PRJNA279274), Li 2011 piggyBac (SRR089408)",
            ],
            "governance_classification": (
                "EXPOSED_CALIBRATION_GENOME_BENCHMARK (NOT a 0%-exposure virgin Tree-of-Life target; "
                "use strictly as a matched cellular-vs-naked methodological calibration benchmark)"
            ),
        },
    }


def _compute_exact_canonical_kmer_uniqueness(seqs: dict[str, str], k: int) -> dict[str, np.ndarray]:
    """Exact collision-free two-strand canonical k-mer uniqueness for 33 <= k <= 64 (1 thread).

    Packs each k-mer into exact (uint64, uint64) = (first 32 bases, trailing k-32 bases) across
    ALL chromosomes (including MT so NUMT collisions are masked) and returns boolean arrays
    `unique_start[i]` (length L - k + 1) for each chromosome indicating that the k-mer `[i, i+k)`
    contains no N and occurs exactly ONCE across both strands of the entire genome.
    """
    if not (33 <= k <= 64):
        raise ValueError(f"k must be in [33, 64], got {k}")
    tail_bases = k - 32
    tail_mask = np.uint64((1 << (2 * tail_bases)) - 1)
    shift_pos = k - 32

    lut = np.full(256, 4, dtype=np.uint8)
    lut[ord("A")] = 0
    lut[ord("C")] = 1
    lut[ord("G")] = 2
    lut[ord("T")] = 3

    def _encode_32mers(arr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        n = arr.size
        m32 = n - 31
        w = np.zeros(m32, dtype=np.uint64)
        # valid32[i] = True iff no base in arr[i:i+32] is >= 4
        bad = (arr >= 4).astype(np.int32)
        cs = np.concatenate(([0], np.cumsum(bad)))
        valid32 = (cs[32:] - cs[:-32]) == 0
        arr_clean = np.where(arr < 4, arr, 0).astype(np.uint64)
        for offset in range(32):
            w = (w << np.uint64(2)) | arr_clean[offset : offset + m32]
        return w, valid32

    chrom_order = list(seqs.keys())
    per_chrom_n: list[tuple[str, int]] = []
    canon_a_list: list[np.ndarray] = []
    canon_b_list: list[np.ndarray] = []
    valid_list: list[np.ndarray] = []

    for c in chrom_order:
        s = seqs[c]
        arr = lut[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]
        n = arr.size
        nk = n - k + 1
        per_chrom_n.append((c, nk))
        if nk <= 0:
            continue

        # Forward 32-mers -> (a_fwd, b_fwd)
        w_f, v32_f = _encode_32mers(arr)
        a_f = w_f[:nk]
        b_f = w_f[shift_pos : shift_pos + nk] & tail_mask
        bad = (arr >= 4).astype(np.int32)
        cs = np.concatenate(([0], np.cumsum(bad)))
        vk = (cs[k:] - cs[:-k]) == 0

        # Reverse-complement array -> 32-mers, then reverse index to align with forward start i
        arr_rc = np.where(arr < 4, 3 - arr, 4)[::-1].copy()
        w_r, _ = _encode_32mers(arr_rc)
        # Forward k-mer [i, i+k) corresponds in arr_rc to [n - (i+k), n - i)
        # Its start in arr_rc is j = n - k - i = (nk - 1) - i
        a_r = w_r[:nk][::-1]
        b_r = (w_r[shift_pos : shift_pos + nk] & tail_mask)[::-1]

        use_f = (a_f < a_r) | ((a_f == a_r) & (b_f <= b_r))
        ca = np.where(use_f, a_f, a_r)
        cb = np.where(use_f, b_f, b_r)

        canon_a_list.append(ca)
        canon_b_list.append(cb)
        valid_list.append(vk)

    all_valid = np.concatenate(valid_list)
    all_a = np.concatenate(canon_a_list)
    all_b = np.concatenate(canon_b_list)
    del canon_a_list, canon_b_list, valid_list

    valid_idx = np.nonzero(all_valid)[0]
    n_valid = valid_idx.size
    keys = np.empty(n_valid, dtype=[("a", "<u8"), ("b", "<u8")])
    keys["a"] = all_a[valid_idx]
    keys["b"] = all_b[valid_idx]
    del all_a, all_b

    order = np.argsort(keys, kind="mergesort")
    sk = keys[order]
    del keys
    # Unique iff strictly different from both immediate neighbors in sorted order
    is_uniq_sorted = np.ones(n_valid, dtype=bool)
    if n_valid > 1:
        same_prev = (sk["a"][1:] == sk["a"][:-1]) & (sk["b"][1:] == sk["b"][:-1])
        is_uniq_sorted[1:] &= ~same_prev
        is_uniq_sorted[:-1] &= ~same_prev
    del sk

    all_uniq = np.zeros(all_valid.size, dtype=bool)
    all_uniq[valid_idx[order]] = is_uniq_sorted
    del valid_idx, order, is_uniq_sorted, all_valid

    out: dict[str, np.ndarray] = {}
    pos = 0
    for c, nk in per_chrom_n:
        if nk <= 0:
            out[c] = np.zeros(0, dtype=bool)
        else:
            out[c] = all_uniq[pos : pos + nk].copy()
            pos += nk
    return out


def _parse_gff_and_viability(
    gff_path: Path,
    fypo_path: Path,
    seqs: dict[str, str],
) -> dict[str, Any]:
    """Parse ASM294v2 RefSeq GFF3 + PomBase FYPOviability.tsv into per-base nuclear masks."""
    viab: dict[str, str] = {}
    for ln in fypo_path.read_text(encoding="utf-8").splitlines():
        if "\t" not in ln:
            continue
        gid, status = ln.split("\t", 1)
        viab[gid.strip()] = status.strip()

    masks: dict[str, dict[str, np.ndarray]] = {}
    for c in NUC_CHROMS:
        L = len(seqs[c])
        masks[c] = {
            "protein_coding_gene": np.zeros(L, dtype=bool),
            "essential_orf": np.zeros(L, dtype=bool),
            "cond_dep_orf": np.zeros(L, dtype=bool),
            "viable_orf": np.zeros(L, dtype=bool),
            "unknown_viab_orf": np.zeros(L, dtype=bool),
            "cds_exon": np.zeros(L, dtype=bool),
            "repeat_ltr_rna_pseudo": np.zeros(L, dtype=bool),
            "has_N": np.frombuffer(seqs[c].encode("ascii"), dtype=np.uint8) == ord("N"),
        }

    gene_counts = Counter()
    feature_counts = Counter()
    with gzip.open(gff_path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9:
                continue
            ch, _, ftype, st_s, en_s, _, _, _, attrs = ps
            if ch not in masks:
                continue
            feature_counts[ftype] += 1
            st = max(int(st_s) - 1, 0)
            en = min(int(en_s), len(seqs[ch]))
            if en <= st:
                continue

            if ftype == "gene":
                ad = {}
                for kv in attrs.split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        ad[k] = v
                biotype = ad.get("gene_biotype", "")
                if biotype == "protein_coding":
                    masks[ch]["protein_coding_gene"][st:en] = True
                    sys_id = ad.get("old_locus_tag", "")
                    if not sys_id:
                        lt = ad.get("locus_tag", "")
                        sys_id = lt[5:] if lt.startswith("SPOM_") else lt
                    vstat = viab.get(sys_id, "not_in_fypo")
                    gene_counts[vstat] += 1
                    if vstat == "inviable":
                        masks[ch]["essential_orf"][st:en] = True
                    elif vstat == "condition-dependent":
                        masks[ch]["cond_dep_orf"][st:en] = True
                    elif vstat == "viable":
                        masks[ch]["viable_orf"][st:en] = True
                    else:
                        masks[ch]["unknown_viab_orf"][st:en] = True
                elif biotype in ("rRNA", "tRNA", "pseudogene"):
                    masks[ch]["repeat_ltr_rna_pseudo"][st:en] = True
            elif ftype == "CDS":
                masks[ch]["cds_exon"][st:en] = True
            elif ftype in ("LONG_TERMINAL_REPEAT", "rRNA", "tRNA", "pseudogene"):
                masks[ch]["repeat_ltr_rna_pseudo"][st:en] = True

    return {
        "fypo_total_rows": len(viab),
        "fypo_status_counts": dict(Counter(viab.values())),
        "nuclear_gff_feature_counts": dict(feature_counts),
        "nuclear_protein_coding_viability_counts": dict(gene_counts),
        "masks": masks,
    }


def _compute_tile_and_split_support(
    seqs: dict[str, str],
    masks: dict[str, dict[str, np.ndarray]],
    umap50: dict[str, np.ndarray],
    umap40: dict[str, np.ndarray],
    tile_bp: int = 500,
) -> dict[str, Any]:
    """Compute exact 500-bp non-overlapping tile counts, nTnnnnAn candidate density, and split capacity."""
    per_chrom_base: dict[str, Any] = {}
    per_chrom_tiles: dict[str, dict[str, np.ndarray]] = {}

    for c in NUC_CHROMS:
        s = seqs[c]
        L = len(s)
        n_tiles = L // tile_bp
        L_trim = n_tiles * tile_bp
        m = masks[c]

        # Base-level mappability (unique 50-mer / 40-mer starting at base i; pad tail with False)
        u50_b = np.zeros(L, dtype=bool)
        u50_b[: umap50[c].size] = umap50[c]
        u40_b = np.zeros(L, dtype=bool)
        u40_b[: umap40[c].size] = umap40[c]

        # Exact nTnnnnAn positions: 0-based start i in [0, L-8] where s[i+1]=='T' and s[i+6]=='A'
        b_arr = np.frombuffer(s.encode("ascii"), dtype=np.uint8)
        is_nt_site = np.zeros(L, dtype=bool)
        is_nt_site[: L - 7] = (b_arr[1 : L - 6] == ord("T")) & (b_arr[6 : L - 1] == ord("A"))

        # Symmetric two-strand mappability at an 8-bp TSD [i, i+8):
        # '+' read covers [i, i+k) -> umap[i]
        # '-' read covers [i+8-k, i+8) -> umap[i+8-k]
        sym_u50 = np.zeros(L, dtype=bool)
        sym_u50[42 : L - 49] = umap50[c][42 : L - 49] & umap50[c][0 : L - 91]
        sym_u40 = np.zeros(L, dtype=bool)
        sym_u40[32 : L - 39] = umap40[c][32 : L - 39] & umap40[c][0 : L - 71]

        # Clean base flags (non-N, non-repeat/LTR/tRNA/rRNA/pseudogene)
        clean_nonrep = (~m["has_N"]) & (~m["repeat_ltr_rna_pseudo"])
        non_ess_orf_mask = ~(m["essential_orf"] | m["cond_dep_orf"])
        strict_non_ess = ~m["essential_orf"]
        intergenic = ~m["protein_coding_gene"]
        dispensable_orf = m["viable_orf"]

        # Usable nTnnnnAn counts per base
        nt_clean_u50 = is_nt_site & clean_nonrep & sym_u50
        nt_clean_u40 = is_nt_site & clean_nonrep & sym_u40
        nt_noness_u40 = nt_clean_u40 & non_ess_orf_mask
        nt_igr_u40 = nt_clean_u40 & intergenic
        nt_disp_u40 = nt_clean_u40 & dispensable_orf

        per_chrom_base[CHROM_LABELS[c]] = {
            "refseq": c,
            "length_bp": L,
            "n_tiles_500bp": n_tiles,
            "frac_umap_k50_start": round(float(u50_b.mean()), 4),
            "frac_umap_k40_start": round(float(u40_b.mean()), 4),
            "frac_protein_coding_gene": round(float(m["protein_coding_gene"].mean()), 4),
            "frac_cds_exon": round(float(m["cds_exon"].mean()), 4),
            "frac_essential_inviable_orf": round(float(m["essential_orf"].mean()), 4),
            "frac_cond_dep_orf": round(float(m["cond_dep_orf"].mean()), 4),
            "frac_viable_orf": round(float(m["viable_orf"].mean()), 4),
            "frac_intergenic": round(float(intergenic.mean()), 4),
            "frac_repeat_ltr_rna_pseudo": round(float(m["repeat_ltr_rna_pseudo"].mean()), 4),
            "n_nTnnnnAn_total": int(is_nt_site.sum()),
            "n_nTnnnnAn_clean_sym_u50": int(nt_clean_u50.sum()),
            "n_nTnnnnAn_clean_sym_u40": int(nt_clean_u40.sum()),
            "n_nTnnnnAn_noness_sym_u40": int(nt_noness_u40.sum()),
            "n_nTnnnnAn_intergenic_sym_u40": int(nt_igr_u40.sum()),
            "n_nTnnnnAn_dispensable_orf_sym_u40": int(nt_disp_u40.sum()),
        }

        # Aggregate strictly into non-overlapping 500-bp tiles
        def _tile_sum(flag: np.ndarray) -> np.ndarray:
            return flag[:L_trim].reshape(n_tiles, tile_bp).sum(axis=1)

        t_n = _tile_sum(m["has_N"])
        t_rep = _tile_sum(m["repeat_ltr_rna_pseudo"])
        t_u50 = _tile_sum(u50_b)
        t_u40 = _tile_sum(u40_b)
        t_ess = _tile_sum(m["essential_orf"])
        t_ess_cd = _tile_sum(m["essential_orf"] | m["cond_dep_orf"])
        t_pc = _tile_sum(m["protein_coding_gene"])
        t_disp = _tile_sum(dispensable_orf)
        t_igr = _tile_sum(intergenic)
        t_nt_u40 = _tile_sum(nt_clean_u40)
        t_nt_noness_u40 = _tile_sum(nt_noness_u40)
        t_nt_igr_u40 = _tile_sum(nt_igr_u40)
        t_nt_disp_u40 = _tile_sum(nt_disp_u40)

        # Tiered tile eligibility masks (explicit definitions)
        m_clean_u50_100 = (t_n == 0) & (t_rep == 0) & (t_u50 == tile_bp)
        m_clean_u40_100 = (t_n == 0) & (t_rep == 0) & (t_u40 == tile_bp)
        m_clean_u40_80 = (t_n == 0) & (t_rep == 0) & (t_u40 >= int(0.8 * tile_bp))
        # Mask essential ORFs (inviable) and condition-dependent ORFs
        m_noness_u40_80 = m_clean_u40_80 & (t_ess_cd == 0) & (t_nt_noness_u40 >= 2)
        m_noness_strict_u40_100 = m_clean_u40_100 & (t_ess_cd == 0) & (t_nt_noness_u40 >= 2)
        m_noness_inviable_only_u40_80 = m_clean_u40_80 & (t_ess == 0) & (t_nt_u40 >= 2)
        # Pure intergenic tiles (100% intergenic OR >=250 bp intergenic with >=2 IGR nTnnnnAn sites)
        m_igr_pure_u40_80 = m_clean_u40_80 & (t_pc == 0) & (t_nt_igr_u40 >= 2)
        m_igr_half_u40_80 = m_clean_u40_80 & (t_igr >= 250) & (t_nt_igr_u40 >= 2)
        # Pure dispensable-ORF tiles (100% viable ORF, >=2 nTnnnnAn sites)
        m_disp_pure_u40_80 = m_clean_u40_80 & (t_disp == tile_bp) & (t_nt_disp_u40 >= 2)
        # Shared-stratum tiles with >=5 usable non-essential nTnnnnAn sites (strong within-tile contrast)
        m_noness_u40_80_ge5 = m_clean_u40_80 & (t_ess_cd == 0) & (t_nt_noness_u40 >= 5)

        per_chrom_tiles[CHROM_LABELS[c]] = {
            "all_tiles": np.ones(n_tiles, dtype=bool),
            "clean_umap_k50_100pct": m_clean_u50_100,
            "clean_umap_k40_100pct": m_clean_u40_100,
            "clean_umap_k40_ge80pct": m_clean_u40_80,
            "non_essential_inviable_only_u40_ge80_ge2nt": m_noness_inviable_only_u40_80,
            "non_essential_incl_conddep_u40_ge80_ge2nt": m_noness_u40_80,
            "non_essential_incl_conddep_u40_100pct_ge2nt": m_noness_strict_u40_100,
            "non_essential_incl_conddep_u40_ge80_ge5nt": m_noness_u40_80_ge5,
            "pure_intergenic_100pct_u40_ge80_ge2nt": m_igr_pure_u40_80,
            "intergenic_ge250bp_u40_ge80_ge2nt": m_igr_half_u40_80,
            "pure_dispensable_orf_100pct_u40_ge80_ge2nt": m_disp_pure_u40_80,
        }

    # Genome-wide totals
    strata_names = list(per_chrom_tiles["I"].keys())
    genome_totals = {}
    for st in strata_names:
        by_c = {cl: int(per_chrom_tiles[cl][st].sum()) for cl in ("I", "II", "III")}
        tot = sum(by_c.values())
        genome_totals[st] = {"total": tot, "by_chrom": by_c}

    # Evaluate single-axis 3-way split schemes on a 12.57 Mb / 3-chromosome genome:
    # Scheme A: Whole-chromosome split (I, II, III)
    scheme_whole_chr = {}
    for st in strata_names:
        by_c = genome_totals[st]["by_chrom"]
        scheme_whole_chr[st] = {
            "chrI_tiles": by_c["I"],
            "chrII_tiles": by_c["II"],
            "chrIII_tiles": by_c["III"],
            "min_split_tiles": min(by_c.values()),
            "all_three_splits_clear_5000": min(by_c.values()) >= 5000,
        }

    # Scheme B: Contiguous buffered-block split (e.g. 250 kb blocks + 50 kb buffer between adjacent blocks,
    # round-robin 0=DEV, 1=VAL_DEV, 2=VAULT_FINAL across concatenated chroms I, II, III)
    def _eval_block_split(block_kb: int, buffer_kb: int) -> dict[str, Any]:
        block_tiles = (block_kb * 1000) // tile_bp
        buf_tiles = (buffer_kb * 1000) // tile_bp
        stride = block_tiles + buf_tiles
        split_masks: dict[str, dict[str, np.ndarray]] = {
            sp: {} for sp in ("DEV", "VAL_DEV", "VAULT_FINAL", "BUFFER")
        }
        block_idx = 0
        for cl in ("I", "II", "III"):
            nt = per_chrom_tiles[cl]["all_tiles"].size
            assign = np.full(nt, -1, dtype=np.int8)  # -1 = buffer
            p = 0
            while p < nt:
                end_blk = min(p + block_tiles, nt)
                assign[p:end_blk] = block_idx % 3
                block_idx += 1
                p += stride
            split_masks["DEV"][cl] = assign == 0
            split_masks["VAL_DEV"][cl] = assign == 1
            split_masks["VAULT_FINAL"][cl] = assign == 2
            split_masks["BUFFER"][cl] = assign == -1

        out_s: dict[str, Any] = {
            "block_kb": block_kb,
            "buffer_kb": buffer_kb,
            "n_blocks_total": block_idx,
            "strata": {},
        }
        for st in strata_names:
            counts = {}
            for sp in ("DEV", "VAL_DEV", "VAULT_FINAL", "BUFFER"):
                counts[sp] = sum(
                    int((per_chrom_tiles[cl][st] & split_masks[sp][cl]).sum()) for cl in ("I", "II", "III")
                )
            counts["dev_clears_5000_floor"] = counts["DEV"] >= 5000
            out_s["strata"][st] = counts
        return out_s

    return {
        "tile_bp": tile_bp,
        "nuclear_total_bp": sum(len(seqs[c]) for c in NUC_CHROMS),
        "per_chrom_base_and_site_summary": per_chrom_base,
        "genome_wide_500bp_tile_counts": genome_totals,
        "split_scheme_whole_chromosome": scheme_whole_chr,
        "split_scheme_250kb_block_50kb_buffer": _eval_block_split(250, 50),
        "split_scheme_200kb_block_25kb_buffer": _eval_block_split(200, 25),
    }


def _audit_gse21960_w52_gating() -> dict[str, Any]:
    """Verify GSE21960 / GSE22211 (12-yeast MNase) metadata showing why W5.2 stays gated."""
    time.sleep(0.4)
    st, _, body, _ = _http_get_retry(
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE22211&targ=all&form=text&view=brief",
        timeout=35,
        retries=4,
        base_delay=1.0,
    )
    if st != 200:
        return {"ok": False, "status": st}
    txt = body.decode("utf-8", errors="replace")
    samples: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    series_design = ""
    for ln in txt.splitlines():
        if ln.startswith("!Series_overall_design ="):
            series_design = ln.split("=", 1)[1].strip()
        elif ln.startswith("^SAMPLE ="):
            if cur is not None:
                samples.append(cur)
            cur = {"gsm": ln.split("=", 1)[1].strip(), "suppl_files": []}
        elif cur is not None:
            if ln.startswith("!Sample_title ="):
                cur["title"] = ln.split("=", 1)[1].strip()
            elif ln.startswith("!Sample_organism_ch1 ="):
                cur["organism"] = ln.split("=", 1)[1].strip()
            elif ln.startswith("!Sample_supplementary_file"):
                cur["suppl_files"].append(ln.split("=", 1)[1].strip().rsplit("/", 1)[-1])
    if cur is not None:
        samples.append(cur)

    w52_target_species = [
        s for s in samples
        if any(k in s.get("title", "").lower() for k in ("glabrata", "albicans", "lipolytica", "cerevisiae"))
    ]
    return {
        "ok": True,
        "superseries": "GSE21960",
        "mnase_subseries": "GSE22211",
        "series_overall_design": series_design,
        "n_mnase_samples": len(samples),
        "all_processed_wigs_are_nucCount_100": all(
            any("nucCount_100.wig.gz" in f for f in s["suppl_files"]) for s in samples
        ),
        "all_samples_use_2008_2009_legacy_fsa_builds": all(
            any(re.search(r"08|09", f) for f in s["suppl_files"]) for s in samples
        ),
        "w52_key_species_samples": w52_target_species,
        "gating_reasons": [
            "No paired in-vitro naked-DNA transposon control exists in Y. lipolytica (Hermes), C. albicans (Ac/Ds or piggyBac), or C. glabrata (Hermes); only S. pombe Guo 2013 supplies a matched cellular-vs-naked Hermes contrast.",
            "GSE21960 is a SuperSeries of 12 microarray expression subseries plus 1 MNase-seq subseries (GSE22211) mapped to legacy 2008-2009 .fsa assemblies with 100-bp extended/smoothed nucCount_100.wig.gz tracks (not chemical dyads and not matched to modern CBS138/SC5314/CLIB122 insertion coordinates without re-alignment).",
            "Each W5.2 fungal genome is similarly small (12.3-20.5 Mb; e.g. C. glabrata 12.3 Mb, C. albicans 14.3 Mb, Y. lipolytica 20.5 Mb) with outgrowth essentiality selection, so testing whether the flank score separates chromatin from intrinsic transposase preference on S. pombe first prevents scaling a confounded assay across four species.",
            "One transposon family per host (or uncalibrated cross-species MNase) conflates transposase sequence preference, library prep, outgrowth selection, and host chromatin architecture.",
        ],
    }


def main() -> None:
    t_start = time.monotonic()

    # 1. Enforce repo locks & frozen Corduroy SHA256 (active under python3 -O)
    locks = tg.enforce_tol_locks()
    so_sha = tg.check_frozen_corduroy_so(REPO_ROOT)

    # 2. Verify local staged ASM294v2 & GSE46975 files exist
    fasta_path = LOCAL_REF_DIR / "spombe_ASM294v2.genomic.fna.gz"
    report_path = LOCAL_REF_DIR / "spombe_ASM294v2.assembly_report.txt"
    align_path = LOCAL_REF_DIR / "GSM1142337_Spombe_Exp1_alignment.txt.gz"
    for p in (fasta_path, report_path, align_path):
        if not p.is_file():
            raise FileNotFoundError(f"Expected local calibration asset missing: {p}")

    # 3. Stage tiny official annotation files (< 2 MB total; well under 200 MB cap)
    gff_path = STAGE0_DIR / "GCF_000002945.1_ASM294v2_genomic.gff.gz"
    fypo_path = STAGE0_DIR / "FYPOviability.tsv"
    staged_gff = _stage_small_file(GFF_URL, gff_path, max_allowed_bytes=10_000_000)
    staged_fypo = _stage_small_file(FYPO_URL, fypo_path, max_allowed_bytes=5_000_000)
    total_new_disk = staged_gff["bytes"] + staged_fypo["bytes"]
    if total_new_disk > MAX_NEW_DISK_BYTES:
        raise RuntimeError(f"New disk budget exceeded: {total_new_disk} > {MAX_NEW_DISK_BYTES}")

    # 4. Load ASM294v2 FASTA & verify assembly report parity
    asm_report = _parse_assembly_report(report_path)
    seqs = _load_asm294v2_fasta(fasta_path)
    rc_seqs = {c: _revcomp(seqs[c]) for c in NUC_CHROMS}
    asm_lengths = {r["refseq_accn"]: r["sequence_length"] for r in asm_report["sequences"]}
    fasta_parity = {}
    for c, s in seqs.items():
        rep_len = asm_lengths.get(c)
        fasta_parity[c] = {
            "chrom_label": CHROM_LABELS.get(c, c),
            "fasta_len": len(s),
            "assembly_report_len": rep_len,
            "length_exact_match": (rep_len == len(s)),
            "n_count": s.count("N"),
            "gc_pct": round(100.0 * (s.count("G") + s.count("C")) / max(len(s) - s.count("N"), 1), 3),
        }
        if rep_len != len(s):
            raise RuntimeError(f"ASM294v2 FASTA length mismatch for {c}: {len(s)} vs {rep_len}")

    # 5. Live accession, PMC, GEO & ENA queries
    ena_guo_real = _query_ena_study("SRA043841")
    ena_wrong_srp007452 = _query_ena_study("SRP007452")
    ena_hickey_real = _query_ena_study("PRJNA279274")
    ena_wrong_srp056345 = _query_ena_study("SRP056345")
    ena_chatterjee_tf1 = _query_ena_study("SRA044888")

    geo_check_guo = _query_geo_gds_count('"SRA043841"[All Fields]')
    geo_check_hickey = _query_geo_gds_count('"PRJNA279274"[All Fields]')

    pmc_guo = _audit_pmc_article("PMC3781984", "10.1534/genetics.113.152744", ".txt")
    pmc_hickey = _audit_pmc_article("PMC4649660", "10.1534/genetics.115.181602", "FileS1.txt")

    # 6. 512 KB HTTP Range probes on Guo 2013 in-vivo & in-vitro FASTQs + HEAD on Hickey WT1
    srr_in_vivo_ftp = next(
        (r["fastq_ftp"] for r in ena_guo_real.get("runs", []) if r["run_accession"] == "SRR327340"),
        "ftp.sra.ebi.ac.uk/vol1/fastq/SRR327/SRR327340/SRR327340.fastq.gz",
    )
    srr_in_vitro_ftp = next(
        (r["fastq_ftp"] for r in ena_guo_real.get("runs", []) if r["run_accession"] == "SRR836165"),
        "ftp.sra.ebi.ac.uk/vol1/fastq/SRR836/SRR836165/SRR836165.fastq.gz",
    )
    junction_in_vivo = _probe_hermes_fastq_junctions("SRR327340_in_vivo", srr_in_vivo_ftp, seqs, rc_seqs)
    junction_in_vitro = _probe_hermes_fastq_junctions("SRR836165_in_vitro", srr_in_vitro_ftp, seqs, rc_seqs)
    hickey_head = _http_head("http://ftp.sra.ebi.ac.uk/vol1/fastq/SRR192/006/SRR1929116/SRR1929116.fastq.gz")

    # Theoretical jitter consequence of pooling unshifted +/- Hermes L-end coordinates (+/-3.5 bp around center)
    unshifted_strand_jitter = tg.phase_jitter_retention([-3.5, 3.5], [0.5, 0.5], freq=1.0 / 10.3)
    one_bp_build_shift_jitter = tg.phase_jitter_retention([0.0, 1.0], [0.5, 0.5], freq=1.0 / 10.3)
    # Verify tol_guard half-base anchor contract on a synthetic 8-bp TSD at target_start=100
    synth_pre = "A" * 100 + "GTACGTAC" + "C" * 100
    synth_occ = synth_pre[:108] + "GGGGGGGGGG" + synth_pre[100:]  # insert len 10 + 8-bp TSD
    rec_check = tg.reconstruct_virtual_empty_site(synth_occ, s=108, e=118, d=8, require_exact_tsd=True)
    if rec_check["is_half"] is not True or rec_check["anchor_half_bp"] != 207 or rec_check["left_index"] != 103:
        raise RuntimeError(f"Unexpected 8-bp TSD anchor check: {rec_check}")

    # 7. Local GSE46975 & prior-exposure audit
    gse46975_audit = _audit_local_gse46975(align_path, asm_lengths)
    prior_exposure = _audit_prior_exposure()

    # 8. Exact canonical k=50 and k=40 mappability + GFF3/FYPOviability 500-bp tile & split audit
    t_map0 = time.monotonic()
    umap50 = _compute_exact_canonical_kmer_uniqueness(seqs, k=50)
    umap40 = _compute_exact_canonical_kmer_uniqueness(seqs, k=40)
    t_map_sec = round(time.monotonic() - t_map0, 3)

    annot = _parse_gff_and_viability(gff_path, fypo_path, seqs)
    tile_support = _compute_tile_and_split_support(seqs, annot["masks"], umap50, umap40, tile_bp=500)

    # 9. W5.2 (GSE21960 / GSE22211) gating verification
    w52_gating = _audit_gse21960_w52_gating()

    # Dynamic strings derived from live probe measurements (zero hard-coded stale speeds/fractions)
    iv_mb_s = junction_in_vivo.get("probe_mb_per_sec")
    vt_mb_s = junction_in_vitro.get("probe_mb_per_sec")
    vt_uniq_frac = junction_in_vitro.get("asm294v2_exact25bp_alignment_sample", {}).get("frac_unique_mapped")
    vt_uniq_pct_str = f"{100.0 * vt_uniq_frac:.2f}%" if isinstance(vt_uniq_frac, (int, float)) else "N/A"
    total_guo_mb = ena_guo_real.get("total_fastq_bytes", 0) / 1e6
    if isinstance(iv_mb_s, (int, float)) and isinstance(vt_mb_s, (int, float)) and iv_mb_s > 0 and vt_mb_s > 0:
        est_hrs_hi = round((total_guo_mb / min(iv_mb_s, vt_mb_s)) / 3600.0, 2)
        est_hrs_lo = round((total_guo_mb / max(iv_mb_s, vt_mb_s)) / 3600.0, 2)
        speed_hazard = (
            f"ENA HTTP 512-KB range probes measured {iv_mb_s:.4f} MB/s (SRR327340) and {vt_mb_s:.4f} MB/s "
            f"(SRR836165), projecting ~{est_hrs_lo:.2f}-{est_hrs_hi:.2f} h over a single plain HTTP stream "
            f"for {total_guo_mb / 1e3:.4f} GB; verify NCBI SRA / AWS S3 / Aspera throughput before bulk staging."
        )
    else:
        speed_hazard = "ENA HTTP range probe speed unavailable; verify NCBI SRA / AWS S3 / Aspera throughput before bulk staging."
    signed_cos_3p5 = round(math.cos(2.0 * math.pi * 3.5 / 10.3), 4)

    elapsed_total = round(time.monotonic() - t_start, 3)

    manifest = {
        "audit_version": "TOL_STAGE0_POMBE_HERMES_C06_v1",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "elapsed_sec": elapsed_total,
        "threads": 1,
        "biological_outcomes_read": False,
        "phase_calculations_run": False,
        "locks_verified": {
            "legacy_mode": locks["legacy"]["mode"],
            "legacy_val_dev_sealed": locks["legacy"]["val_dev_sealed"],
            "legacy_vault_final_sealed": locks["legacy"]["vault_final_sealed"],
            "tol_mode": locks["tol"]["mode"],
            "frozen_corduroy_so_sha256": so_sha,
        },
        "disk_budget_audit": {
            "max_new_disk_bytes": MAX_NEW_DISK_BYTES,
            "new_staged_bytes": total_new_disk,
            "new_staged_mb": round(total_new_disk / 1e6, 3),
            "within_budget": total_new_disk <= MAX_NEW_DISK_BYTES,
            "staged_files": {
                "asm294v2_gff3": staged_gff,
                "pombase_fypo_viability": staged_fypo,
            },
        },
        "accession_and_schema_audit": {
            "guo_2013_hermes": {
                "citation": "Guo et al. 2013, Genetics 195(2):599-609 (PMC3781984, DOI 10.1534/genetics.113.152744)",
                "ena_sra043841": ena_guo_real,
                "ena_srp007452_misattribution_check": {
                    "is_guo_2013": False,
                    "actual_study_note": "SRP007452 resolves to PRJNA48939 (454 GS FLX Titanium WGS of SP4075-00), NOT Guo 2013 Hermes; SRA043841 resolves to SRP007662.",
                    "ena_record": ena_wrong_srp007452,
                },
                "linked_geo_gse": geo_check_guo,
                "pmc_audit": pmc_guo,
                "replicate_and_confounder_summary": {
                    "n_cellular_biological_replicates": 1,
                    "n_naked_in_vitro_replicates": 1,
                    "cellular_run": "SRR327340 (SRX089126; Illumina Genome Analyzer II; 50 nt SE; 45,918,527 reads; 2.010 GB)",
                    "naked_run": "SRR836165 (SRX272855; Illumina HiSeq 2500; 100 nt SE; 28,504,491 reads; 1.779 GB)",
                    "reported_unique_insertions_in_vivo": 360513,
                    "reported_unique_insertions_in_vitro": 1362743,
                    "unique_vs_clonal_depth": (
                        "Guo 2013 Table S4 collapses reads to unique (coordinate, orientation) pairs with NO UMI; "
                        "clonal/PCR duplicates and independent recurrent hits at the same (pos, strand) are indistinguishable. "
                        "Raw ENA FASTQs (3.789 GB total) retain both unique coordinates and raw read counts."
                    ),
                    "library_asymmetry_hazards": [
                        "Zero biological replicates per condition (n=1 cellular vs n=1 naked); library batch effects are fully confounded with condition.",
                        "Platform and read-length mismatch: GAII 50 nt (10 nt TIR + 40 nt genomic) vs HiSeq 2500 100 nt (44 nt TIR/oligo prefix + 56 nt genomic); must trim both libraries to matched 40 nt genomic length before alignment.",
                        "Cellular library underwent ~74-80 generations (12 serial dilutions) + 5-FOA/G418 selection -> strong essential-ORF and fitness-defect outgrowth depletion absent in naked DNA.",
                        f"Raw SRR836165 slice shows high non-genomic / donor-oligo fraction (only {vt_uniq_pct_str} uniquely mapping to ASM294v2 in 512 KB slice), requiring strict unique genomic alignment filtering.",
                        speed_hazard,
                    ],
                },
            },
            "hickey_2015_tf1_positive_control": {
                "citation": "Hickey et al. 2015, Genetics 201(3):905-924 (PMC4649660, DOI 10.1534/genetics.115.181602)",
                "ena_prjna279274": ena_hickey_real,
                "ena_srp056345_misattribution_check": {
                    "is_hickey_2015": False,
                    "actual_study_note": "SRP056345 resolves to PRJNA278740 (Dolicheulota formosensis land snail WGS), NOT Hickey 2015; PRJNA279274 resolves to SRP056486.",
                    "ena_record": ena_wrong_srp056345,
                },
                "linked_geo_gse": geo_check_hickey,
                "pmc_audit": pmc_hickey,
                "srr1929116_head_check": hickey_head,
                "replicate_and_control_summary": {
                    "n_wt_biological_replicates": 3,
                    "n_sap1_1_biological_replicates": 3,
                    "sra_metadata_typo": "Both SRR1929113 and SRR1929114 are titled 'Experiment 2' in SRA/ENA for Sap1-1 mutant (representing Expt 1 & Expt 2 alongside SRR1927213 Expt 3).",
                    "unique_vs_clonal_depth": "Uses 8N random UMI serial-number library (pHL2944, Chatterjee 2014), resolving true independent insertion counts per nucleotide (1,086,402 WT; 512,312 sap1-1).",
                    "positive_control_role": "Hickey 2015 Fig. 7 already published ~10-bp sine-wave periodicity of Tf1 insertions around Sap1 motifs (+19/-9 peaks; 87% of insertions in Sap1 peaks); serves as a known positive control for ~10 bp periodicity detection and Sap1-motif aliasing.",
                },
            },
            "chatterjee_2014_tf1_companion": {
                "citation": "Chatterjee et al. 2014, NAR (SRA044888 -> SRP007761)",
                "ena_sra044888": ena_chatterjee_tf1,
            },
        },
        "hermes_junction_and_tsd_contract": {
            "tsd_length_bp": 8,
            "consensus_motif": "nTnnnnAn (self-reverse-complementary 8-bp palindrome)",
            "is_half": True,
            "tol_guard_verification": {
                "d": 8,
                "example_target_start_0based": 100,
                "target_end_0based_half_open": 108,
                "anchor_half_bp": rec_check["anchor_half_bp"],
                "left_index": rec_check["left_index"],
                "is_half": rec_check["is_half"],
                "midpoint_0based": rec_check["left_index"] + 0.5,
            },
            "strand_conventions_from_left_tir_reads": {
                "plus_strand_read_5p_genomic_p0_0based": "TSD spans [p0, p0 + 8); center = p0 + 3.5 (anchor_half_bp = 2*p0 + 7, left_index = p0 + 3, is_half = True)",
                "minus_strand_read_5p_genomic_p0_0based_on_plus_ref": "TSD spans [p0 - 7, p0 + 1); center = p0 - 3.5 (anchor_half_bp = 2*p0 - 7, left_index = p0 - 4, is_half = True)",
                "opposite_strand_same_tsd_separation_bp": 7,
                "unshifted_pm3p5_bp_pooling_jitter": unshifted_strand_jitter,
                "signed_cosine_at_3p5_bp_10p3": signed_cos_3p5,
                "one_bp_build_shift_50_50_jitter": one_bp_build_shift_jitter,
                "critical_note": (
                    f"Pooling raw + and - L-end coordinates without +/-3.5 bp centering separates opposite strands "
                    f"by 7 bp (cos(2*pi*3.5/10.3) = {signed_cos_3p5:.4f}), severely attenuating or inverting 10.3 bp phase. "
                    "Both libraries require TIR trimming anchored on '...TTCTCTG' (10 nt in SRR327340 vs 44 nt in SRR836165)."
                ),
            },
            "live_fastq_range_verification_on_asm294v2": {
                "in_vivo_SRR327340": junction_in_vivo,
                "in_vitro_SRR836165": junction_in_vitro,
            },
        },
        "reference_assembly_and_h4s47c_parity": {
            "local_ref_dir": str(LOCAL_REF_DIR),
            "asm294v2_fasta_sha256": tg.sha256_file(fasta_path),
            "asm294v2_assembly_report": asm_report,
            "fasta_vs_assembly_report_parity": fasta_parity,
            "build_crosswalk_verdict": {
                "local_reference": "ASM294v2 (GCA_000002945.2 / GCF_000002945.1; nuclear I=5,579,133, II=4,539,804, III=2,452,883; total 12,571,820 bp; MT=19,431 bp)",
                "gse46975_h4s47c_build": "PomBase version 16.28 (released 03-10-2012), chr1/chr2/chr3 -> ASM294v2 coordinates (all sampled GSM1142337 coordinates within ASM294v2 bounds; requires chr1/2/3 -> NC_003424.3/NC_003423.3/NC_003421.2 renaming).",
                "guo_2013_build": "Sanger Center February 2011 chromosome contigs (explicitly cited in PMC3781984 Results; predates PomBase v16.28 / ASM294v2 release).",
                "mandatory_safeguard": (
                    "Do NOT blindly lift Guo 2013 Table S4 (Feb 2011) coordinates onto ASM294v2 / GSE46975 without "
                    "100% nTnnnnAn sequence-parity validation across chromosome arms; re-aligning raw SRR327340 + SRR836165 "
                    "(3.789 GB total, trimmed to matched 40 nt genomic length) directly onto ASM294v2 eliminates both "
                    "Feb-2011 coordinate drift and PMC reCAPTCHA friction."
                ),
            },
            "local_gse46975_h4s47c_audit": gse46975_audit,
        },
        "prior_exposure_audit": prior_exposure,
        "effective_dev_support_asm294v2": {
            "exact_kmer_mappability_runtime_sec": t_map_sec,
            "annotation_summary": {
                "fypo_total_rows": annot["fypo_total_rows"],
                "fypo_status_counts": annot["fypo_status_counts"],
                "nuclear_gff_feature_counts": annot["nuclear_gff_feature_counts"],
                "nuclear_protein_coding_viability_counts": annot["nuclear_protein_coding_viability_counts"],
            },
            "tile_and_split_support": tile_support,
        },
        "w52_multispecies_gating": w52_gating,
    }

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[OK] Wrote {OUT_JSON} in {elapsed_total:.2f}s (new disk={total_new_disk/1e6:.2f} MB)")


if __name__ == "__main__":
    main()
