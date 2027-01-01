"""EXP T-TSS Stage 1 (P4): Committed 2025-2026 Forward-Citation & Scoop Recheck.

Queries live public scholarly APIs (EuropePMC, OpenAlex, CrossRef) for 2025-2026 forward
citations of the 5 closest prior-art works in ``docs/pos_lab/SCOOP_CHECK_T_TSS.md`` plus
targeted keyword searches on rotational nucleosome positioning, out-of-clade zero-shot
transfer, and evolutionary nucleosome displacement. Writes ``results/t_tss/p4_scoop_recheck.json``.
Zero AST ``assert`` statements (``OMP_NUM_THREADS=1 python3 -O`` safe).
"""
from __future__ import annotations

import argparse, json, sys, time, urllib.parse, urllib.request
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[3]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from investigations.tree_of_life.t_tss.guard import check_path_allowed

DEFAULT_OUT = REPO_ROOT / "results" / "t_tss" / "p4_scoop_recheck.json"
USER_AGENT = "weft-phase-scoop-recheck/1.0 (mailto:research@weft-phase.local)"

SEED_WORKS: tuple[dict[str, str], ...] = (
    {"key": "dreos_2016", "label": "Dreos et al. 2016 PLoS Comput Biol", "doi": "10.1371/journal.pcbi.1005144"},
    {"key": "microeuk_1117_2025", "label": "1,117 microeukaryotes A/T structure (PMC12146615, 2025)", "pmcid": "PMC12146615"},
    {"key": "nar_2019_wwss", "label": "Five-genome WW/SS analysis (NAR 2019)", "doi": "10.1093/nar/gkz544"},
    {"key": "quantize_rot_settings", "label": "Rotational settings quantize nucleosome movement (PMID 42862719)", "pmid": "42862719"},
    {"key": "mola_2026_preprint", "label": "Mola chromatin sequence preprint (2026)", "doi": "10.64898/2026.10.29.762992"},
    {"key": "nucpos_2021", "label": "nuCpos chemical-map predictor (BMC Bioinformatics 2021)", "doi": "10.1186/s12859-021-04240-2"},
)

KEYWORD_QUERIES: tuple[dict[str, str], ...] = (
    {"key": "rotational_quantize_2025_2026", "epmc": '("rotational settings" OR "quantize nucleosome") AND PUB_YEAR:[2025 TO 2026]', "openalex": "rotational settings quantize nucleosome movement"},
    {"key": "evolutionary_nuc_displacement_2025_2026", "epmc": '("nucleosome" AND ("displacement" OR "shift") AND ("evolutionary" OR "divergence" OR "ortholog") AND ("rotational" OR "10 bp" OR "10.3")) AND PUB_YEAR:[2025 TO 2026]', "openalex": "sequence predicted evolutionary nucleosome displacement rotational"},
    {"key": "zero_shot_cross_species_nuc_2025_2026", "epmc": '("nucleosome positioning" AND ("zero-shot" OR "cross-species" OR "unseen species" OR "out-of-clade") AND "promoter") AND PUB_YEAR:[2025 TO 2026]', "openalex": "zero-shot cross-species nucleosome positioning promoter sequence"},
    {"key": "mola_nucpos_2025_2026", "epmc": '("nuCpos" OR ("Mola" AND "nucleosome" AND "promoter")) AND PUB_YEAR:[2025 TO 2026]', "openalex": "nuCpos nucleosome positioning promoter 2025 2026"},
    {"key": "yeast_chlamy_rotational_2025_2026", "epmc": '(("Saccharomyces paradoxus" OR "Saccharomyces mikatae" OR "Chlamydomonas") AND "nucleosome" AND ("rotational" OR "10 bp" OR "TSS")) AND PUB_YEAR:[2025 TO 2026]', "openalex": "Saccharomyces paradoxus Chlamydomonas nucleosome rotational positioning"},
)


def _get_json(url: str, *, timeout: float = 20.0) -> tuple[dict[str, Any] | None, str | None]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    for attempt in range(2):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace")), None
        except Exception as exc:
            err = f"{type(exc).__name__}: {exc}"
            if attempt == 0:
                time.sleep(0.8)
    return None, err


def _brief_oa(w: dict[str, Any]) -> dict[str, Any]:
    return {
        "id": w.get("id"), "doi": w.get("doi"), "year": w.get("publication_year"),
        "title": w.get("display_name") or w.get("title"),
        "cited_by_count": w.get("cited_by_count"),
        "venue": ((w.get("primary_location") or {}).get("source") or {}).get("display_name"),
    }


def _brief_epmc(r: dict[str, Any]) -> dict[str, Any]:
    return {
        "pmid": r.get("pmid"), "pmcid": r.get("pmcid"), "doi": r.get("doi"),
        "year": r.get("pubYear"), "title": r.get("title"), "journal": r.get("journalTitle"),
    }


def _check_seed_work(seed: dict[str, str]) -> dict[str, Any]:
    rec: dict[str, Any] = dict(seed)
    oa_work, oa_err = None, None
    if "doi" in seed:
        oa_work, oa_err = _get_json(f"https://api.openalex.org/works/https://doi.org/{urllib.parse.quote(seed['doi'], safe='')}")
    elif "pmid" in seed:
        oa_work, oa_err = _get_json(f"https://api.openalex.org/works/pmid:{seed['pmid']}")
    elif "pmcid" in seed:
        oa_work, oa_err = _get_json(f"https://api.openalex.org/works/pmcid:{seed['pmcid']}")

    if oa_work and oa_work.get("id"):
        rec["openalex_seed"] = _brief_oa(oa_work)
        oa_id = str(oa_work["id"]).rsplit("/", 1)[-1]
        c_url = f"https://api.openalex.org/works?filter=cites:{oa_id},publication_year:2025-2026&sort=cited_by_count:desc&per-page=15"
        c_data, c_err = _get_json(c_url)
        rec["openalex_2025_2026_forward_citations"] = {
            "total_count": int((c_data or {}).get("meta", {}).get("count", 0)) if c_data else None,
            "top_works": [_brief_oa(w) for w in (c_data or {}).get("results", [])],
            "error": c_err,
        }
    else:
        rec["openalex_seed"] = {"found": False, "error": oa_err}

    if "doi" in seed:
        cr_data, cr_err = _get_json(f"https://api.crossref.org/works/{urllib.parse.quote(seed['doi'], safe='')}")
        msg = (cr_data or {}).get("message") if isinstance(cr_data, dict) else None
        rec["crossref_seed"] = {
            "found": msg is not None,
            "title": (msg.get("title") or [None])[0] if msg else None,
            "is_referenced_by_count": msg.get("is-referenced-by-count") if msg else None,
            "published_parts": ((msg.get("published") or {}).get("date-parts") or [None])[0] if msg else None,
            "error": cr_err,
        }

    q = f'DOI:"{seed["doi"]}"' if "doi" in seed else (f'EXT_ID:{seed["pmid"]}' if "pmid" in seed else f'PMCID:{seed["pmcid"]}')
    ep_data, ep_err = _get_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(q)}&format=json&pageSize=5")
    hits = ((ep_data or {}).get("resultList") or {}).get("result", [])
    rec["europepmc_seed"] = {"hit_count": len(hits), "top": _brief_epmc(hits[0]) if hits else None, "error": ep_err}
    if hits and hits[0].get("id") and hits[0].get("source"):
        src, eid = hits[0]["source"], hits[0]["id"]
        ec_data, ec_err = _get_json(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{src}/{eid}/citations?format=json&page=1&pageSize=25")
        cits = ((ec_data or {}).get("citationList") or {}).get("citation", [])
        cits_2526 = [_brief_epmc(c) for c in cits if str(c.get("pubYear", "")).isdigit() and int(c["pubYear"]) >= 2025]
        rec["europepmc_2025_2026_citations"] = {"total_reported": (ec_data or {}).get("hitCount"), "recent_2025_2026_sample": cits_2526[:15], "error": ec_err}
    return rec


def _run_keyword_query(spec: dict[str, str]) -> dict[str, Any]:
    ep_url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?query={urllib.parse.quote(spec['epmc'])}&format=json&pageSize=15&sort=CITED+desc"
    ep_data, ep_err = _get_json(ep_url)
    ep_hits = ((ep_data or {}).get("resultList") or {}).get("result", [])
    oa_url = f"https://api.openalex.org/works?search={urllib.parse.quote(spec['openalex'])}&filter=publication_year:2025-2026&sort=relevance_score:desc&per-page=15"
    oa_data, oa_err = _get_json(oa_url)
    oa_hits = (oa_data or {}).get("results", [])
    return {
        "key": spec["key"],
        "europepmc": {"hit_count": (ep_data or {}).get("hitCount"), "top_hits": [_brief_epmc(r) for r in ep_hits[:10]], "error": ep_err},
        "openalex": {"hit_count": ((oa_data or {}).get("meta") or {}).get("count"), "top_hits": [_brief_oa(w) for w in oa_hits[:10]], "error": oa_err},
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="EXP T-TSS P4 2025-2026 Forward-Citation & Scoop Recheck")
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    args = parser.parse_args(argv)
    out_path = check_path_allowed(args.out)
    t0 = time.time()
    seeds = [_check_seed_work(s) for s in SEED_WORKS]
    keywords = [_run_keyword_query(q) for q in KEYWORD_QUERIES]
    payload = {
        "stage": "EXP_T_TSS_STAGE1_P4_SCOOP_RECHECK",
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 2),
        "seed_forward_citations": seeds,
        "keyword_searches_2025_2026": keywords,
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(f"Scoop recheck written to {out_path} in {payload['elapsed_sec']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
