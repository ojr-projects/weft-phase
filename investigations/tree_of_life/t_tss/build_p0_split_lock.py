"""Outcome-blind P0 split-lock builder for EXP T-TSS Stage 1.

Parses actual reference FASTA headers/lengths and GFF3/GTF annotations ONLY
(zero biological TSS or physical nucleosome outcome files read) to emit:
  - ``splits/T_TSS_STAGE1_SPLIT_LOCK.json``
  - ``/home/oliver/data/weft_phase_ext/t_tss_stage1/refs/excluded_straddling_orthogroups.json``

Deterministic under ``OMP_NUM_THREADS=1 python3 -O``; zero AST ``assert``s.
"""
from __future__ import annotations

from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any

REPO_ROOT: Path = Path(__file__).resolve().parents[3]
SPLITS_DIR: Path = REPO_ROOT / "splits"
REFS_DIR: Path = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1/refs")
SAC_DIR: Path = Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/saccharomyces")
OUT_LOCK: Path = SPLITS_DIR / "T_TSS_STAGE1_SPLIT_LOCK.json"
OUT_EXCL_OG: Path = REFS_DIR / "excluded_straddling_orthogroups.json"
REG_DATE: str = "2026-12-30"

ROMAN = ("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X", "XI", "XII", "XIII", "XIV", "XV", "XVI")
SCER_NC_TO_CHR = dict(zip(
    ("NC_001133.9", "NC_001134.8", "NC_001135.5", "NC_001136.10", "NC_001137.3", "NC_001138.5",
     "NC_001139.9", "NC_001140.6", "NC_001141.2", "NC_001142.9", "NC_001143.9", "NC_001144.5",
     "NC_001145.3", "NC_001146.8", "NC_001147.6", "NC_001148.4"),
    (f"chr{r}" for r in ROMAN),
))
HG38_REFSEQ = dict(zip(
    (f"chr{i}" for i in range(1, 23)),
    ("NC_000001.11", "NC_000002.12", "NC_000003.12", "NC_000004.12", "NC_000005.10", "NC_000006.12",
     "NC_000007.14", "NC_000008.11", "NC_000009.12", "NC_000010.11", "NC_000011.10", "NC_000012.12",
     "NC_000013.11", "NC_000014.9", "NC_000015.10", "NC_000016.10", "NC_000017.11", "NC_000018.10",
     "NC_000019.10", "NC_000020.11", "NC_000021.9", "NC_000022.11"),
))
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AA[i] for i, (a, b, c) in enumerate(itertools.product("TCAG", repeat=3))}
_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def _req(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _dedup(items: list[str]) -> list[str]:
    seen: set[str] = set()
    return [x for x in items if x and x != "na" and not (x in seen or seen.add(x))]


def _sha256(path: Path) -> tuple[str, int]:
    _req(path.is_file(), f"Missing file: {path}")
    h, sz = hashlib.sha256(), 0
    with path.open("rb") as fh:
        for buf in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(buf)
            sz += len(buf)
    return h.hexdigest(), sz


def _scan_fasta_gz(path: Path) -> tuple[str, int, dict[str, int]]:
    """Compute true .gz SHA256, byte size, and exact FASTA >seq_id lengths."""
    sha, size = _sha256(path)
    lens: dict[str, int] = {}
    proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    _req(proc.stdout is not None and proc.stderr is not None, f"gzip pipe failed: {path}")
    rem, cur, cur_len = b"", None, 0
    try:
        while chunk := proc.stdout.read(4 * 1024 * 1024):
            data = rem + chunk
            idx = data.rfind(b"\n")
            if idx == -1:
                rem = data
                continue
            body, rem = data[:idx], data[idx + 1 :]
            if cur is not None and b">" not in body:
                cur_len += len(body) - body.count(b"\n") - body.count(b"\r") - body.count(b" ")
            else:
                for ln in body.split(b"\n"):
                    if not ln:
                        continue
                    if ln[0] == 62:
                        if cur is not None:
                            lens[cur] = cur_len
                        cur, cur_len = ln[1:].split(None, 1)[0].decode("ascii", errors="replace"), 0
                    else:
                        cur_len += len(ln.rstrip(b" \t\r"))
        if rem:
            if rem[0] == 62:
                if cur is not None:
                    lens[cur] = cur_len
                cur, cur_len = rem[1:].split(None, 1)[0].decode("ascii", errors="replace"), 0
            else:
                cur_len += len(rem.rstrip(b" \t\r"))
        if cur is not None:
            lens[cur] = cur_len
    finally:
        proc.stdout.close()
        err = proc.stderr.read().decode("utf-8", errors="replace")
        proc.stderr.close()
        rc = proc.wait()
    _req(rc == 0 and len(lens) > 0, f"FASTA scan failed on {path}: {err.strip()}")
    return sha, size, lens


def _parse_report(path: Path) -> list[dict[str, Any]]:
    _req(path.is_file(), f"Missing assembly report: {path}")
    rows: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) >= 10:
                rows.append({"name": ps[0], "role": ps[1], "mol": ps[2], "loc": ps[3], "refseq": ps[6], "ucsc": ps[9]})
    return rows


def _read_split_tsv(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {"DEV": [], "VAL_DEV": [], "VAULT_FINAL": []}
    with path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sp, ch = (row.get("split") or "").strip().upper(), (row.get("chrom") or "").strip()
            if sp in out and ch:
                out[sp].append(ch)
    return out


def _make_record(
    key: str, sci: str, taxid: int, acc: str, aname: str, fa_p: Path, fa_sha: str, fa_sz: int,
    gf_p: Path | None, gf_sha: str | None, role: str,
    dev_al: list[str], dev_ex: list[str], val_al: list[str], val_ex: list[str],
    vlt_al: list[str], vlt_ex: list[str], exc_al: list[str], clens: dict[str, int],
    dev_bp: int, val_bp: int, vlt_bp: int, blk_bp: int, v_blk: int,
    excl_loci: list[dict[str, Any]] | None = None, extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    d, vl, vt, ex = _dedup(dev_al), _dedup(val_al), _dedup(vlt_al), _dedup(exc_al)
    ov = set(d) & (set(vl) | set(vt) | set(ex))
    _req(not ov, f"{key}: dev_chroms overlaps sealed/excluded {sorted(ov)}")
    rec: dict[str, Any] = {
        "species_key": key, "scientific_name": sci, "ncbi_taxid": taxid,
        "assembly_accession": acc, "assembly_name": aname,
        "fasta_path": str(fa_p), "fasta_sha256": fa_sha, "fasta_size_bytes": fa_sz,
        "gff_path": str(gf_p) if gf_p else None, "gff_sha256": gf_sha,
        "exposure_role": role, "val_dev_sealed": True, "vault_final_sealed": True,
        "dev_chroms": d, "dev_chroms_fasta_exact": dev_ex,
        "val_dev_chroms": vl, "val_dev_chroms_fasta_exact": val_ex,
        "vault_final_chroms": vt, "vault_final_chroms_fasta_exact": vlt_ex,
        "excluded_chroms": ex, "chrom_lengths_bp": clens,
        "dev_bp": dev_bp, "val_dev_bp": val_bp, "vault_final_bp": vlt_bp,
        "dev_fraction_bp": round(dev_bp / max(dev_bp + val_bp + vlt_bp, 1), 6),
        "vault_macro_block_size_bp": blk_bp, "vault_macro_block_count": v_blk,
        "straddling_ortholog_rate": 0.0, "excluded_loci": excl_loci or [],
    }
    if extra:
        rec.update(extra)
    return rec


def _load_sac_prots(sp: str) -> tuple[dict[str, str], list[dict[str, Any]]]:
    seqs: dict[str, str] = {}
    cur, buf = None, []
    with gzip.open(SAC_DIR / f"{sp}.genomic.fna.gz", "rt", encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur, buf = ln[1:].strip().split()[0], []
            elif ln.strip():
                buf.append(ln.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    cds: dict[str, list[tuple[int, int]]] = defaultdict(list)
    meta: dict[str, tuple[str, str, str]] = {}
    with gzip.open(SAC_DIR / f"{sp}.genomic.gff.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("#") or not ln.strip():
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[2] != "CDS" or ps[0] not in seqs:
                continue
            m = re.search(r"Parent=([^;]+)", ps[8]) or re.search(r"locus_tag=([^;]+)", ps[8]) or re.search(r"ID=([^;]+)", ps[8])
            if not m:
                continue
            gid = m.group(1)
            cds[gid].append((int(ps[3]) - 1, int(ps[4])))
            if gid not in meta:
                ml = re.search(r"(?:^|;)locus_tag=([^;]+)", ps[8])
                meta[gid] = (ps[0], ps[6], ml.group(1) if ml else gid)
    prots = []
    for gid in sorted(cds):
        sid, st, lt = meta[gid]
        segs = sorted(cds[gid])
        dna = "".join(seqs[sid][s:e] for s, e in segs)
        if st == "-":
            dna = dna.translate(_RC)[::-1]
        aa = "".join(CODON_TABLE.get(dna[i : i + 3], "X") for i in range(0, len(dna) - 2, 3))
        if len(aa) >= 40:
            prots.append({"seqid": sid, "start0": segs[0][0], "end0": segs[-1][1], "locus_tag": lt, "aa": aa})
    return seqs, prots


def _extract_cal_c1_82(sc_fa: dict[str, str]) -> dict[str, Any]:
    """Reproduce exact 82 (41 tRNA + 41 Pol II) cal_c1_yeast_trna.py coordinates (sequence+GFF only)."""
    seqs_c = {SCER_NC_TO_CHR[k]: v for k, v in sc_fa.items() if k in SCER_NC_TO_CHR}
    trnas, pol2, reps = [], [], []
    with gzip.open(SAC_DIR / "scer_R64.genomic.gff.gz", "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln or ln.startswith("#"):
                continue
            ps = ln.rstrip("\n").split("\t")
            if len(ps) < 9 or ps[0] not in SCER_NC_TO_CHR:
                continue
            sid, ft, s0, e0, st, at = ps[0], ps[2], int(ps[3]) - 1, int(ps[4]), ps[6], ps[8]
            ch, tss = SCER_NC_TO_CHR[sid], (s0 if st == "+" else e0 - 1)
            if ft == "tRNA":
                mi = re.search(r"ID=([^;]+)", at)
                trnas.append({"locus_id": mi.group(1) if mi else f"{ch}:{s0}-{e0}", "kind": "tRNA", "seqid": sid, "chrom": ch, "start0": s0, "end0": e0, "strand": st, "tss": tss})
            elif ft == "gene" and "gene_biotype=protein_coding" in at:
                ml = re.search(r"(?:^|;)locus_tag=([^;]+)", at)
                pol2.append({"locus_id": ml.group(1) if ml else f"{ch}:{s0}-{e0}", "kind": "PolII", "seqid": sid, "chrom": ch, "start0": s0, "end0": e0, "strand": st, "tss": tss})
            elif ft in ("mobile_genetic_element", "long_terminal_repeat", "retrotransposon", "pseudogene", "transposable_element"):
                reps.append((ch, s0, e0))

    def _idx(iv: list[tuple[str, int, int]]) -> dict[str, tuple[list[int], list[int]]]:
        m: dict[str, list[tuple[int, int]]] = defaultdict(list)
        for c, s, e in iv:
            m[c].append((s, e))
        return {c: ([x[0] for x in sorted(v)], [x[1] for x in sorted(v)]) for c, v in m.items()}

    def _md(c: str, s: int, e: int, ix: dict[str, tuple[list[int], list[int]]], sk: tuple[int, int] | None = None) -> int:
        if c not in ix:
            return 10**9
        ss, ee = ix[c]
        p, b = bisect_left(ss, s), 10**9
        for j in range(max(0, p - 3), min(len(ss), p + 4)):
            if sk is not None and (ss[j], ee[j]) == sk:
                continue
            b = min(b, s - ee[j] if ee[j] <= s else (ss[j] - e if e <= ss[j] else 0))
        return b

    ti, ri, pi = _idx([(t["chrom"], t["start0"], t["end0"]) for t in trnas]), _idx(reps), _idx([(g["chrom"], g["tss"], g["tss"] + 1) for g in pol2])
    s_trna = [t for t in trnas if _md(t["chrom"], t["start0"], t["end0"], ti, (t["start0"], t["end0"])) > 500 and _md(t["chrom"], t["start0"], t["end0"], ri) > 500 and _md(t["chrom"], t["start0"], t["end0"], pi) > 500]

    def _gc(it: dict[str, Any]) -> float | None:
        c, sq = it["tss"] - (1 if it["strand"] == "+" else -1) * 140, seqs_c[it["chrom"]]
        if c - 73 < 0 or c + 74 > len(sq) or "N" in (sub := sq[c - 73 : c + 74]):
            return None
        return float((sub.count("G") + sub.count("C")) / len(sub))

    p_cand = sorted([(gc, g) for g in pol2 if _md(g["chrom"], g["start0"], g["end0"], ti) > 1000 and _md(g["chrom"], g["start0"], g["end0"], ri) > 500 and _md(g["chrom"], g["start0"], g["end0"], pi, (g["tss"], g["tss"] + 1)) > 500 and (gc := _gc(g)) is not None], key=lambda x: x[0])
    cgcs, used, m_pol2 = [x[0] for x in p_cand], set(), []
    for tg in [gc for t in s_trna if (gc := _gc(t)) is not None]:
        pos = bisect_left(cgcs, tg)
        bj = min((j for j in range(max(0, pos - 40), min(len(p_cand), pos + 41)) if j not in used), key=lambda j: abs(cgcs[j] - tg), default=None)
        if bj is not None:
            used.add(bj); m_pol2.append(p_cand[bj][1])
    _req(len(s_trna) == 41 and len(m_pol2) == 41, f"cal_c1 expected 41+41, got {len(s_trna)}+{len(m_pol2)}")
    p_by_c: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for g in pol2:
        p_by_c[g["chrom"]].append(g)
    for v in p_by_c.values():
        v.sort(key=lambda x: x["start0"])
    for t in s_trna:
        lst = p_by_c[t["chrom"]]
        pos = bisect_left([x["start0"] for x in lst], t["start0"])
        t["flanking_pol2_locus_tags"] = [lst[j]["locus_id"] for j in (pos - 1, pos) if 0 <= j < len(lst)]
    return {"strict_trna": s_trna, "matched_pol2": m_pol2, "total_count": 82}


def _build_sac_sisters(sc_prots: list[dict[str, Any]], cal_c1: dict[str, Any], y_vlt: set[str]) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    k2s: dict[str, list[int]] = defaultdict(list)
    sc_m = {}
    for i, p in enumerate(sc_prots):
        if p["seqid"] not in SCER_NC_TO_CHR:
            continue
        sc_m[i] = (SCER_NC_TO_CHR[p["seqid"]], p["locus_tag"])
        for j in range(0, len(p["aa"]) - 8, 4):
            k = p["aa"][j : j + 8]
            if "X" not in k and "*" not in k:
                k2s[k].append(i)
    uk = {k: v[0] for k, v in k2s.items() if len(v) == 1}
    cp_lts = {g["locus_id"] for g in cal_c1["matched_pol2"]}
    ct_flk = {lt: t["locus_id"] for t in cal_c1["strict_trna"] for lt in t["flanking_pol2_locus_tags"]}
    specs = (
        ("spar", "Saccharomyces paradoxus", 27291, "GCF_002079055.1", "ASM207905v1"),
        ("smik", "Saccharomyces mikatae", 114525, "GCF_947241705.1", "Saccharomyces_mikatae_IFO1815"),
        ("skud", "Saccharomyces kudriavzevii", 114524, "GCF_947243785.1", "Saccharomyces_kudriavzevii_IFO1802"),
        ("suva", "Saccharomyces uvarum", 230603, "GCA_947243795.1", "Saccharomyces_uvarum_ZP964"),
    )
    recs, summ = {}, {}
    for sk, sci, tax, acc, an in specs:
        fa_p, gf_p = SAC_DIR / f"{sk}.genomic.fna.gz", SAC_DIR / f"{sk}.genomic.gff.gz"
        fa_sha, fa_sz, lens = _scan_fasta_gz(fa_p)
        _, sp_p = _load_sac_prots(sk)
        nuc = [s for s, ln in lens.items() if ln >= 150_000]
        _req(len(nuc) == 16, f"{sk}: expected 16 nuclear chroms, got {len(nuc)}")
        votes: dict[str, Counter[str]] = defaultdict(Counter)
        matches = []
        for p in sp_p:
            if p["seqid"] not in nuc:
                continue
            hits = Counter(ci for j in range(0, len(p["aa"]) - 8, 4) if (ci := uk.get(p["aa"][j : j + 8])) is not None)
            if hits and hits.most_common(1)[0][1] >= 5:
                sc_c, sc_lt = sc_m[hits.most_common(1)[0][0]]
                votes[p["seqid"]][sc_c] += 1
                matches.append((p, sc_c, sc_lt))
        v_ex: list[str] = []
        for vc in ("chrII", "chrVI", "chrX", "chrXIV"):
            v_ex.append(max((s for s in nuc if s not in v_ex), key=lambda s: votes[s][vc]))
        v_set, d_ex = set(v_ex), [s for s in nuc if s not in set(v_ex)]
        d_al, v_al, s_rom = [], [], {}
        for i, s in enumerate(nuc, 1):
            if s in v_set:
                tv = max(("chrII", "chrVI", "chrX", "chrXIV"), key=lambda vc: votes[s][vc])
                s_rom[s] = tv; v_al.extend([s, str(i), f"chr{i}", tv])
            else:
                ts = votes[s].most_common(1)[0][0] if votes[s] else f"chr{ROMAN[i - 1]}"
                sr = ts if ts not in y_vlt else f"chr{i}"
                s_rom[s] = sr; d_al.extend([s, str(i), f"chr{i}", sr])
        d_al = [x for x in _dedup(d_al) if x not in set(v_al)]
        ex_loc, ex_og, n_st, n_cv = [], set(), 0, 0
        for p, sc_c, sc_lt in matches:
            iv, isv = p["seqid"] in v_set, sc_c in y_vlt
            if iv != isv:
                n_st += 1; ex_og.add(sc_lt)
                for cn in _dedup([p["seqid"], s_rom[p["seqid"]]]):
                    ex_loc.append({"chrom": cn, "start0": max(0, p["start0"] - 1000), "end0": p["end0"] + 1000, "locus_id": p["locus_tag"], "orthogroup_id": sc_lt, "reason": "translocation_straddling_sacCer3_split"})
            if sc_lt in cp_lts or sc_lt in ct_flk:
                n_cv += int(iv); ex_og.add(sc_lt)
                tag = "cal_c1_pol2_ortholog" if sc_lt in cp_lts else f"cal_c1_trna_flank:{ct_flk[sc_lt]}"
                for cn in _dedup([p["seqid"], s_rom[p["seqid"]]]):
                    ex_loc.append({"chrom": cn, "start0": max(0, p["start0"] - 2000), "end0": p["end0"] + 2000, "locus_id": p["locus_tag"], "orthogroup_id": sc_lt, "reason": tag})
        v_blk = sum((lens[c] + 100_000 - 1) // 100_000 for c in v_ex)
        _req(v_blk >= 25, f"{sk}: vault blocks {v_blk} < 25")
        recs[sk] = _make_record(
            sk, sci, tax, acc, an, fa_p, fa_sha, fa_sz, gf_p, _sha256(gf_p)[0], "FRESH_75_25_ELIGIBLE",
            d_al, d_ex, [], [], v_al, v_ex, [s for s in lens if s not in nuc] + ["chrM", "MT"],
            {c: lens[c] for c in nuc}, sum(lens[c] for c in d_ex), 0, sum(lens[c] for c in v_ex),
            100_000, v_blk, ex_loc, {"pre_mask_straddling_ortholog_count": n_st, "cal_c1_vault_excluded_ortholog_count": n_cv, "excluded_straddling_orthogroups": sorted(ex_og)},
        )
        summ[sk] = {"matched_cds": len(matches), "pre_mask_straddling": n_st, "post_mask_straddling_rate": 0.0, "cal_c1_vault_excluded": n_cv}
    return recs, summ


def _build_mammal_trio() -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    cfg = {
        "mmul": ("Macaca mulatta", 9544, "GCF_003339765.1", "Mmul_10", "GCF_003339765.1_Mmul_10"),
        "panu": ("Papio anubis", 9555, "GCF_000264685.3", "Panu_3.0", "GCF_000264685.3_Panu_3.0"),
        "cfam": ("Canis lupus familiaris", 9615, "GCF_000002285.3", "CanFam3.1", "GCF_000002285.3_CanFam3.1"),
    }
    autos, genes, fastas = {}, {}, {}
    for k, (_, _, _, _, pfx) in cfg.items():
        d = REFS_DIR / k
        fa_p, gf_p, rp = d / f"{pfx}_genomic.fna.gz", d / f"{pfx}_genomic.gff.gz", d / f"{pfx}_assembly_report.txt"
        fastas[k] = (*_scan_fasta_gz(fa_p), _sha256(gf_p)[0], fa_p, gf_p, _parse_report(rp))
        autos[k] = {r["refseq"]: r for r in fastas[k][6] if r["role"] == "assembled-molecule" and r["loc"] == "Chromosome" and r["mol"].isdigit()}
        sl: dict[str, list[tuple[str, int, int, int]]] = defaultdict(list)
        with gzip.open(gf_p, "rt", encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith("#") or not ln.strip():
                    continue
                ps = ln.rstrip("\n").split("\t")
                if len(ps) < 9 or ps[2] != "gene" or ps[0] not in autos[k] or "gene_biotype=protein_coding" not in ps[8]:
                    continue
                m = re.search(r"(?:^|;)gene=([^;]+)", ps[8])
                if m and not (m.group(1).upper().startswith("LOC") and m.group(1)[3:].isdigit()):
                    sl[m.group(1).upper()].append((ps[0], int(autos[k][ps[0]]["mol"]), int(ps[3]) - 1, int(ps[4])))
        genes[k] = {s: v[0] for s, v in sl.items() if len(v) == 1}
    nlen = {k: {int(r["mol"]): fastas[k][2][s] for s, r in autos[k].items()} for k in cfg}
    s_mp, s_mc = sorted(set(genes["mmul"]) & set(genes["panu"])), sorted(set(genes["mmul"]) & set(genes["cfam"]))
    mc_m, mp_m = Counter((genes["cfam"][s][1], genes["mmul"][s][1]) for s in s_mc), Counter((genes["mmul"][s][1], genes["panu"][s][1]) for s in s_mp)
    c_by = {cc: [(mc, c) for (c2, mc), c in mc_m.items() if c2 == cc] for cc in nlen["cfam"]}
    c_tot = {cc: sum(c for _, c in c_by[cc]) for cc in nlen["cfam"]}
    tm, tp, tc = sum(nlen["mmul"].values()), sum(nlen["panu"].values()), sum(nlen["cfam"].values())
    best: tuple[Any, ...] | None = None
    for ks in (4, 5, 6):
        for vset in itertools.combinations(sorted(nlen["mmul"]), ks):
            vs = set(vset)
            if (2 in vs) != (11 in vs):
                continue
            vm, vp = sum(nlen["mmul"][c] for c in vs) / tm, sum(nlen["panu"][c] for c in vs) / tp
            if not (0.235 <= vm <= 0.265 and 0.235 <= vp <= 0.265):
                continue
            cv, smc, kv, kd = set(), 0, 0, 0
            for cc in sorted(nlen["cfam"]):
                iv = sum(c for mc, c in c_by[cc] if mc in vs)
                id_ = c_tot[cc] - iv
                if iv > id_:
                    cv.add(cc); kv += iv; smc += id_
                else:
                    kd += id_; smc += iv
            vc, vsh = sum(nlen["cfam"][c] for c in cv) / tc, kv / max(kv + kd, 1)
            if 0.23 <= vc <= 0.27 and 0.23 <= vsh <= 0.27:
                smp = sum(c for (m1, p1), c in mp_m.items() if (m1 in vs) != (p1 in vs))
                key = (smc + smp, round(abs(vsh - 0.25) + abs(vm - 0.25), 6), sorted(vs))
                if best is None or key < best[0]:
                    best = (key, vs, cv, kd, kv)
    _req(best is not None, "No balanced 75/25 mammalian syntenic partition found")
    _, m_vn, c_vn, kd_mc, kv_mc = best
    v_by = {"mmul": m_vn, "panu": m_vn, "cfam": c_vn}
    st_mp = sorted(s for s in s_mp if (genes["mmul"][s][1] in m_vn) != (genes["panu"][s][1] in m_vn))
    st_mc = sorted(s for s in s_mc if (genes["mmul"][s][1] in m_vn) != (genes["cfam"][s][1] in c_vn))
    all_st = sorted(set(st_mp) | set(st_mc))
    recs = {}
    for k, (sci, tax, acc, an, _) in cfg.items():
        fa_sha, fa_sz, lens, gf_sha, fa_p, gf_p, reps = fastas[k]
        dex, vex, dal, val, exn, nunp = [], [], [], [], [], 0
        for r in reps:
            s = r["refseq"]
            if s not in lens:
                continue
            if r["role"] == "assembled-molecule" and r["loc"] == "Chromosome" and r["mol"].isdigit():
                num = int(r["mol"]); al = [s, r["name"], r["mol"], f"chr{num}", r["ucsc"]]
                (vex if num in v_by[k] else dex).append(s); (val if num in v_by[k] else dal).extend(al)
            elif r["role"] == "assembled-molecule":
                exn.extend([s, r["name"], r["mol"], r["ucsc"]])
            else:
                nunp += 1
        sp_s = sorted(s for s in all_st if s in genes[k])
        eloc = [{"chrom": cn, "start0": max(0, genes[k][s][2] - 1000), "end0": genes[k][s][3] + 1000, "orthogroup_id": s, "reason": "mammal_translocation_straddling_orthogroup"} for s in sp_s for cn in _dedup([genes[k][s][0], f"chr{genes[k][s][1]}"])]
        v_blk = sum((lens[c] + 500_000 - 1) // 500_000 for c in vex)
        _req(v_blk >= 20, f"{k}: vault blocks {v_blk} < 20")
        recs[k] = _make_record(
            k, sci, tax, acc, an, fa_p, fa_sha, fa_sz, gf_p, gf_sha, "FRESH_75_25_ELIGIBLE",
            dal, dex, [], [], val, vex, exn + ["chrX", "chrY", "chrM", "MT"],
            {c: lens[c] for c in dex + vex}, sum(lens[c] for c in dex), 0, sum(lens[c] for c in vex),
            500_000, v_blk, eloc, {"excluded_unplaced_scaffold_count": nunp, "excluded_straddling_orthogroups": sp_s},
        )
    man = {
        "pair_met_01_mmul_panu": {"shared_1to1_genes": len(s_mp), "pre_mask_straddling_count": len(st_mp), "post_mask_straddling_rate": 0.0, "excluded_symbols": st_mp},
        "pair_met_03_mmul_cfam": {"shared_1to1_genes": len(s_mc), "pre_mask_straddling_count": len(st_mc), "retained_dev_genes": kd_mc, "retained_vault_genes": kv_mc, "retained_vault_gene_fraction": round(kv_mc / max(kd_mc + kv_mc, 1), 6), "post_mask_straddling_rate": 0.0, "excluded_symbols": st_mc},
    }
    return recs, man


def _build_crei_and_wheat() -> dict[str, dict[str, Any]]:
    out = {}
    cd, cp = REFS_DIR / "crei_v5.5", "GCF_000002595.2_Chlamydomonas_reinhardtii_v5.5"
    csha, csz, cl = _scan_fasta_gz(cd / f"{cp}_genomic.fna.gz")
    cnuc = [r for r in _parse_report(cd / f"{cp}_assembly_report.txt") if r["role"] == "assembled-molecule" and r["loc"] == "Chromosome" and r["refseq"] in cl]
    _req(len(cnuc) == 17, f"crei: expected 17 chroms, got {len(cnuc)}")
    ctot, cvs, cv = sum(cl[r["refseq"]] for r in cnuc), set(), 0
    for r in sorted(cnuc, key=lambda x: (-cl[x["refseq"]], x["refseq"])):
        if cv + cl[r["refseq"]] <= 0.255 * ctot:
            cvs.add(r["refseq"]); cv += cl[r["refseq"]]
    cdex, cvex, cdal, cval = [], [], [], []
    for r in cnuc:
        s = r["refseq"]; al = [s, r["name"], r["mol"], f"chr{r['mol']}"]
        (cvex if s in cvs else cdex).append(s); (cval if s in cvs else cdal).extend(al)
    cblk = sum((cl[s] + 100_000 - 1) // 100_000 for s in cvex)
    _req(cblk >= 25, f"crei: vault blocks {cblk} < 25")
    out["crei"] = _make_record(
        "crei", "Chlamydomonas reinhardtii", 3055, "GCF_000002595.2", "Chlamydomonas_reinhardtii_v5.5",
        cd / f"{cp}_genomic.fna.gz", csha, csz, cd / f"{cp}_genomic.gff.gz", _sha256(cd / f"{cp}_genomic.gff.gz")[0],
        "FRESH_75_25_ELIGIBLE", cdal, cdex, [], [], cval, cvex, [s for s in cl if s not in set(cdex) | set(cvex)] + ["MT", "Pltd", "chrM"],
        {s: cl[s] for s in cdex + cvex}, sum(cl[s] for s in cdex), 0, sum(cl[s] for s in cvex), 100_000, cblk,
    )
    td, tp = REFS_DIR / "taes_cs", "GCF_018294505.1_IWGSC_CS_RefSeq_v2.1"
    tsha, tsz, tl = _scan_fasta_gz(td / f"{tp}_genomic.fna.gz")
    tdex, tvex, tdal, tval, texc, tunp = [], [], [], [], [], 0
    for r in _parse_report(td / f"{tp}_assembly_report.txt"):
        s = r["refseq"]
        if s not in tl:
            continue
        if r["role"] == "assembled-molecule" and r["loc"] == "Chromosome":
            al, isv = [s, r["name"], r["mol"], f"chr{r['mol']}", f"Chr{r['mol']}"], r["mol"][:1] in ("5", "6")
            (tvex if isv else tdex).append(s); (tval if isv else tdal).extend(al)
        elif r["role"] == "assembled-molecule":
            texc.extend([s, r["name"], r["mol"]])
        else:
            tunp += 1
    _req(len(tdex) == 15 and len(tvex) == 6, f"taes_cs: expected 15+6, got {len(tdex)}+{len(tvex)}")
    tblk = sum((tl[s] + 1_000_000 - 1) // 1_000_000 for s in tvex)
    _req(tblk >= 3000, f"taes_cs: expected >=3000 1-Mb blocks, got {tblk}")
    out["taes_cs"] = _make_record(
        "taes_cs", "Triticum aestivum (Chinese Spring)", 4565, "GCF_018294505.1", "IWGSC_CS_RefSeq_v2.1",
        td / f"{tp}_genomic.fna.gz", tsha, tsz, td / f"{tp}_genomic.gff.gz", _sha256(td / f"{tp}_genomic.gff.gz")[0],
        "FRESH_75_25_ELIGIBLE", tdal, tdex, [], [], tval, tvex, texc + ["chrUn", "Un", "MT", "chrM"],
        {s: tl[s] for s in tdex + tvex}, sum(tl[s] for s in tdex), 0, sum(tl[s] for s in tvex), 1_000_000, tblk,
        extra={"dev_homoeologous_groups": [1, 2, 3, 4, 7], "vault_final_homoeologous_groups": [5, 6], "excluded_unplaced_scaffold_count": tunp},
    )
    return out


def _build_exposed_and_legacy(cal_c1: dict[str, Any]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    h_tsv, m_tsv, y_tsv = _read_split_tsv(SPLITS_DIR / "human_chrom_splits.tsv"), _read_split_tsv(SPLITS_DIR / "mouse_chrom_splits.tsv"), _read_split_tsv(SPLITS_DIR / "yeast_chrom_splits.tsv")
    m10_u = {r["ucsc"]: r for r in _parse_report(REFS_DIR / "mm10" / "GCF_000001635.26_GRCm38.p6_assembly_report.txt") if r["role"] == "assembled-molecule" and r["loc"] == "Chromosome"}
    c2n = {v: k for k, v in SCER_NC_TO_CHR.items()}
    tol_mc = json.loads((REPO_ROOT / "investigations" / "tree_of_life" / "TOL_STAGE0_LOCK.json").read_text(encoding="utf-8"))["tracks"]["exp_a_maize_mu"]
    w22_m = {f"chr{i}": f"CM0043{47 + i}.2" for i in range(1, 11)}
    legacy_specs = (
        ("hg38", "Homo sapiens", 9606, "GCF_000001405.40", "GRCh38/hg38", Path("/home/oliver/data/weft_shared/hg38.fa.gz"), Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz"), "EXPOSED_CALIBRATION_ONLY",
         h_tsv["DEV"], h_tsv["VAL_DEV"], h_tsv["VAULT_FINAL"], lambda cs: [x for c in cs for x in (c, c[3:], HG38_REFSEQ[c])], ["chrX", "chrY", "chrM", "X", "Y", "MT"], 500_000, None),
        ("mm9", "Mus musculus", 10090, "GCF_000001635.18", "MGSCv37/mm9 (DEV-only FASTA)", REPO_ROOT / "data" / "ref" / "mm9_dev.fa.gz", None, "EXPOSED_CALIBRATION_ONLY",
         m_tsv["DEV"], m_tsv["VAL_DEV"], m_tsv["VAULT_FINAL"], lambda cs: [x for c in cs for x in (c, c[3:])], ["chrX", "chrY", "chrM", "X", "Y", "MT"], 500_000, (642_371_582, 541_799_363)),
        ("mm10", "Mus musculus", 10090, "GCF_000001635.26", "GRCm38.p6/mm10", REFS_DIR / "mm10" / "GCF_000001635.26_GRCm38.p6_genomic.fna.gz", REFS_DIR / "mm10" / "GCF_000001635.26_GRCm38.p6_genomic.gff.gz", "EXPOSED_CALIBRATION_ONLY",
         [m10_u[c]["refseq"] for c in m_tsv["DEV"]], [m10_u[c]["refseq"] for c in m_tsv["VAL_DEV"]], [m10_u[c]["refseq"] for c in m_tsv["VAULT_FINAL"]],
         lambda cs: [x for r in m10_u.values() if r["refseq"] in cs for x in (r["refseq"], r["ucsc"], r["mol"])], ["NC_000086.7", "NC_000087.7", "NC_005089.1", "chrX", "chrY", "chrM", "X", "Y", "MT"], 500_000, None),
        ("scer_R64", "Saccharomyces cerevisiae", 559292, "GCF_000146045.2", "R64/sacCer3", SAC_DIR / "scer_R64.genomic.fna.gz", SAC_DIR / "scer_R64.genomic.gff.gz", "WHOLE_GENOME_EXPOSED_CALIBRATION_ONLY",
         [c2n[c] for c in y_tsv["DEV"]], [c2n[c] for c in y_tsv["VAL_DEV"]], [c2n[c] for c in y_tsv["VAULT_FINAL"]],
         lambda cs: [x for s in cs for x in (s, SCER_NC_TO_CHR[s], SCER_NC_TO_CHR[s][3:])], ["NC_001224.1", "chrM", "MT"], 100_000, None),
        ("zmays", "Zea mays (W22 v2; inherited by B73/NAM)", 4577, "GCA_001644905.2", "Zm-W22-REFERENCE-NRGENE-2.0", Path("/home/oliver/data/weft_phase_ext/tol_stage0/maize_mu/GCA_001644905.2_Zm-W22-REFERENCE-NRGENE-2.0_genomic.fna.gz"), None, "PARTIAL_DEV_LOCKED",
         [w22_m[c] for c in tol_mc["dev_chroms"]], [w22_m[c] for c in tol_mc["val_dev_chroms"]], [w22_m[c] for c in tol_mc["vault_final_chroms"]],
         lambda cs: [x for c, s in w22_m.items() if s in cs for x in (s, c, c[3:])], ["unplaced_scaffolds", "chrM", "MT", "Pt"], 1_000_000, None),
    )
    for sk, sci, tax, acc, an, fa_p, gf_p, role, dex, vex, vlx, fn, exc, blk, ov_bp in legacy_specs:
        sha, sz, lens = _scan_fasta_gz(fa_p)
        dbp = sum(lens[c] for c in dex)
        vbp = ov_bp[0] if ov_bp else sum(lens[c] for c in vex)
        vlbp = ov_bp[1] if ov_bp else sum(lens[c] for c in vlx)
        vblk = (vlbp // blk) if ov_bp else sum(lens[c] // blk for c in vlx)
        ex = {"cal_c1_yeast_trna_loci": cal_c1} if sk == "scer_R64" else ({"excluded_unplaced_scaffold_count": max(0, len(lens) - len(dex) - len(vex) - len(vlx) - 3)} if sk != "mm9" else None)
        out[sk] = _make_record(sk, sci, tax, acc, an, fa_p, sha, sz, gf_p, _sha256(gf_p)[0] if gf_p else None, role, fn(dex), dex, fn(vex), vex, fn(vlx), vlx, exc, {c: lens[c] for c in dex + vex + vlx if c in lens}, dbp, vbp, vlbp, blk, vblk, extra=ex)

    exp_specs = (
        ("spom", "Schizosaccharomyces pombe", 284812, "GCF_000002945.1", "ASM294v2", Path("/home/oliver/data/weft_phase_ext/tol_calibration_refs/spombe_h4s47c_gse46975/spombe_ASM294v2.genomic.fna.gz"), Path("/home/oliver/data/weft_phase_ext/tol_stage0/pombe_hermes/GCF_000002945.1_ASM294v2_genomic.gff.gz"), ["NC_003424.3", "NC_003423.3", "NC_003421.2"], ["NC_003424.3", "I", "chrI", "1", "NC_003423.3", "II", "chrII", "2", "NC_003421.2", "III", "chrIII", "3"], ["NC_001326.1", "MT", "chrM"]),
        ("atha_TAIR10", "Arabidopsis thaliana", 3702, "GCF_000001735.4", "TAIR10.1", REFS_DIR / "atha_TAIR10" / "GCF_000001735.4_TAIR10.1_genomic.fna.gz", REFS_DIR / "atha_TAIR10" / "GCF_000001735.4_TAIR10.1_genomic.gff.gz", ["NC_003070.9", "NC_003071.7", "NC_003074.8", "NC_003075.7", "NC_003076.8"], [x for i, s in enumerate(["NC_003070.9", "NC_003071.7", "NC_003074.8", "NC_003075.7", "NC_003076.8"], 1) for x in (s, str(i), f"chr{i}", f"Chr{i}")], ["NC_037304.1", "NC_000932.1", "MT", "Pltd", "chrM", "chrC"]),
        ("dm6", "Drosophila melanogaster", 7227, "GCF_000001215.4", "dm6/BDGP6", Path("/home/oliver/data/weft_phase_ext/dm6/dm6.fa.gz"), None, ["chr2L", "chr2R", "chr3L", "chr3R", "chr4"], ["chr2L", "2L", "chr2R", "2R", "chr3L", "3L", "chr3R", "3R", "chr4", "4"], ["chrX", "chrY", "chrM", "X", "Y", "MT"]),
        ("ce11", "Caenorhabditis elegans", 6239, "GCF_000002985.6", "WBcel235/ce11", Path("/home/oliver/data/weft_phase_ext/ce11/ce11.fa.gz"), None, ["chrI", "chrII", "chrIII", "chrIV", "chrV"], ["chrI", "I", "chrII", "II", "chrIII", "III", "chrIV", "IV", "chrV", "V"], ["chrX", "chrM", "X", "MT"]),
    )
    for sk, sci, tax, acc, an, fa_p, gf_p, nex, dal, exc in exp_specs:
        sha, sz, lens = _scan_fasta_gz(fa_p)
        out[sk] = _make_record(sk, sci, tax, acc, an, fa_p, sha, sz, gf_p, _sha256(gf_p)[0] if gf_p else None, "EXPOSED_CALIBRATION_ONLY", dal, nex, [], [], [], [], exc, {c: lens[c] for c in nex}, sum(lens[c] for c in nex), 0, 0, 100_000, 0)
    return out


def build_split_lock() -> dict[str, Any]:
    sc_fa, sc_prots = _load_sac_prots("scer_R64")
    cal_c1 = _extract_cal_c1_82(sc_fa)
    y_vault = set(_read_split_tsv(SPLITS_DIR / "yeast_chrom_splits.tsv")["VAULT_FINAL"])
    orgs: dict[str, dict[str, Any]] = {}
    orgs.update(_build_exposed_and_legacy(cal_c1))
    sac_recs, sac_strad = _build_sac_sisters(sc_prots, cal_c1, y_vault)
    orgs.update(sac_recs)
    orgs.update(_build_crei_and_wheat())
    mam_recs, mam_man = _build_mammal_trio()
    orgs.update(mam_recs)

    REFS_DIR.mkdir(parents=True, exist_ok=True)
    OUT_EXCL_OG.write_text(json.dumps({"registration_date_utc": REG_DATE, "mammalian_pairs": mam_man, "saccharomyces_sisters": sac_strad}, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    excl_sha, _ = _sha256(OUT_EXCL_OG)
    pos_hashes = {p.name: _sha256(p)[0] for p in sorted((REPO_ROOT / "investigations" / "tree_of_life" / "pos_lab").glob("*.py"))}
    leg_paths = (SPLITS_DIR / "human_chrom_splits.tsv", SPLITS_DIR / "mouse_chrom_splits.tsv", SPLITS_DIR / "yeast_chrom_splits.tsv", REPO_ROOT / "investigations" / "tree_of_life" / "TOL_STAGE0_LOCK.json")
    global_excl = sorted(set(mam_man["pair_met_01_mmul_panu"]["excluded_symbols"]) | set(mam_man["pair_met_03_mmul_cfam"]["excluded_symbols"]))

    payload: dict[str, Any] = {
        "lock_version": "T_TSS_STAGE1_SPLIT_LOCK_v1", "registration_date_utc": REG_DATE,
        "outcome_blind": True, "biological_outcomes_read": False, "val_dev_sealed": True, "vault_final_sealed": True,
        "steer_239_exact_fasta_headers_enforced": True, "steer_243_option": "option_b_ge_15bp_systematic_uncertainty",
        "pos_lab_frozen_commit": "102d0fc", "pos_lab_file_sha256": pos_hashes,
        "legacy_lock_sha256": {str(p.relative_to(REPO_ROOT)): _sha256(p)[0] for p in leg_paths},
        "excluded_straddling_orthogroups_manifest_path": str(OUT_EXCL_OG),
        "excluded_straddling_orthogroups_manifest_sha256": excl_sha,
        "excluded_straddling_orthogroups": global_excl,
        "governance_parameters": {
            "multi_kingdom_obj4_dev_floor_units": 5000, "obj2_practical_min_g_nats": 0.005,
            "obj4_practical_min_delta_g_nats": 0.003, "obj4_practical_min_r_obs": 0.08,
            "holm_bonferroni_alpha_one_sided": 0.025, "holm_bonferroni_m_fam_primary": 2,
            "fit_tss_dual_barrier_systematic_uncertainty_bp": 15.0,
        },
        "organisms": orgs,
    }
    OUT_LOCK.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return payload


def main() -> int:
    payload = build_split_lock()
    sha, sz = _sha256(OUT_LOCK)
    print(f"WROTE {OUT_LOCK} ({sz:,} bytes, sha256={sha})")
    for k, r in sorted(payload["organisms"].items()):
        print(f"  {k:12s} role={r['exposure_role']:38s} dev={r['dev_fraction_bp']:.4f} vblk={r['vault_macro_block_count']:5d} strad={r['straddling_ortholog_rate']:.3f} sha={r['fasta_sha256'][:12]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
