"""Pass 48: independent seal check. Chromosome sets are hard-coded here, not read through SplitGuard."""
import glob, json, sys
from pathlib import Path
import numpy as np
ROOT = Path("/home/oliver/data/weft_phase_ext/t_tss_stage1")
REPO = Path("/home/oliver/code/weft-phase")
L = json.load(open(REPO/"splits/T_TSS_STAGE1_SPLIT_LOCK.json"))["organisms"]
HUM_SEALED = {f"chr{i}" for i in (4,6,12,14,18,21,2,8,10,16,20)}
MUS_SEALED_N = {"NC_0000%s" % x for x in ("70.6","72.6","78.6","80.6","84.6","68.7","74.6","76.6","82.6")} | {f"chr{i}" for i in (4,6,12,14,18,2,8,10,16)}
SCER_SEALED = {"NC_001136.10","NC_001140.6","NC_001144.5","NC_001148.4","NC_001134.8","NC_001138.5","NC_001142.9","NC_001146.8"}
sealed_all = {}
for sp, r in L.items():
    for c in r["val_dev_chroms"] + r["vault_final_chroms"]: sealed_all.setdefault(sp, set()).add(c)
print("lock human sealed == hard-coded:", {c for c in sealed_all["hg38"] if c.startswith("chr")} == HUM_SEALED)
print("lock mouse sealed covers hard-coded:", {c for c in sealed_all["mm10"] if c.startswith("chr")} == {c for c in MUS_SEALED_N if c.startswith("chr")})
print("lock scer sealed == hard-coded:", {c for c in sealed_all["scer_R64"] if c.startswith("NC")} == SCER_SEALED)
accs = {c: sp for sp, s in sealed_all.items() for c in s if "." in c}   # accession-style names are unambiguous
npzs = sorted(ROOT.glob("staged/**/*.npz")); print("npz files:", len(npzs)); bad = 0
excl = set(json.load(open(REPO/"splits/T_TSS_STAGE1_SPLIT_LOCK.json"))["excluded_straddling_orthogroups"])
for p in npzs:
    d = np.load(p, allow_pickle=False); ck = [k for k in d.files if "chrom" in k.lower() or "block" in k.lower()]
    seen = set()
    for k in ck:
        if d[k].dtype.kind in "US": seen |= {str(x).split(":")[0] for x in np.unique(d[k])}
    hit = {c for c in seen if c in accs}
    if "hg38" in p.name: hit |= seen & HUM_SEALED
    if "mm10" in p.name: hit |= seen & MUS_SEALED_N
    og = [k for k in d.files if "orthogroup" in k or k.endswith("gene_id") or "human_symbol" in k]
    st = sum(len(set(map(str, np.unique(d[k]))) & excl) for k in og if d[k].dtype.kind in "US")
    bad += bool(hit) or bool(st)
    print(f"{p.relative_to(ROOT/'staged')} n_chrom={len(seen)} sealed_hits={sorted(hit)} straddling_ids={st} keys={ck[:4]} og_keys={og[:3]} role={d['exposure_role'] if 'exposure_role' in d.files else '-'}")
for p in sorted(ROOT.glob("staged/**/*.json")):
    t = p.read_text(); j = json.loads(t); calls = j.get("calls", []) if isinstance(j, dict) else []
    s = {str(c.get("chrom")) for c in calls}; h = {c for c in s if c in accs} | (s & HUM_SEALED if "hg38" in p.name else set()) | (s & MUS_SEALED_N if "mm10" in p.name else set())
    bad += bool(h); print("JSON", p.name, len(calls), "sealed_hits", sorted(h))
allf = [str(p) for p in ROOT.glob("**/*")]
print("conringia paths:", [p for p in allf if any(t in p.lower() for t in ("conringia","planisiliqua","gca_900108845"))])
print("scratch bytes:", sum(Path(p).stat().st_size for p in allf if "/scratch" in p and Path(p).is_file()))
print("other staged files:", [str(p.relative_to(ROOT)) for p in ROOT.glob("staged/**/*") if p.is_file() and p.suffix not in (".npz",".json")])
print("FILES WITH A PROBLEM:", bad)
