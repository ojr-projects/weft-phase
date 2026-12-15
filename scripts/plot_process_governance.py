"""Repository process diagram: research, audit and split timeline of WEFT-Phase.

REPOSITORY DOCUMENTATION ONLY. This figure is never embedded in the manuscript PDF, never numbered as a
paper figure and never cited in manuscript prose (docs/MANUSCRIPT_PROTOCOL.md section 1 item 4).

Provenance of every mark (nothing is typed in by hand except layout and the short comb wording):
  * Audit passes: every ``## Pass <id> — ...`` header of docs/audit/AUDIT_LOG.md (ids, order and dates).
    The verdict class of each pass is asserted against a verbatim phrase from that pass's own text.
  * Steers: every ``**Steer N `[BLOCKING|WORDING]`**`` definition inside a pass's "Steers" / "New steer(s)"
    section; each is asserted to be defined exactly once, numbered 1..N without gaps, and its defining pass
    is cross-checked against the steer ledger in AUDIT_STATE.md. Waivers are parsed from the definition line
    (``→ [WAIVED — O.J.R.]``; ``part [WAIVED — O.J.R.]``) and from the AUDIT_STATE ledger ("waived — O.J.R.").
  * Steer category: assigned by the keyword rules in ``CATEGORY_RULES`` below (first match wins), applied to
    the steer's bold title; when the title has fewer than five words the first sentence or list item that
    follows is appended. Steers with no title and a list body fall through to "wording & records".
  * Test dot ledgers: pass/fail flags read from the committed confirmatory JSONs listed in ``LEDGERS``.
    The one post-unblinding fix (v1.1.0 GSE119249 genome-build bug) is parsed from the committed run log
    (before) and the committed JSON (after).
  * Padlocks: SHA256 prefixes recomputed from committed files where the file is not held-out data
    (AUDIT3_LOCK.json, runner scripts, the frozen Rust binary), otherwise parsed from the committed
    pre-registration / run JSON that records them; git commits are shown where the freeze was a commit.
  * Comb wording: each entry carries an evidence token that is asserted to occur in the committed record.

Writes figures/process_governance.png and figures/process_governance.pdf.
"""
from __future__ import annotations

import hashlib
import json
import re
from collections import Counter

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle, Polygon, Arc

import figstyle_phase as fs

fs.setup()
REPO = fs.REPO
LOG = (REPO / "docs/audit/AUDIT_LOG.md").read_text()
STATE = (REPO / "AUDIT_STATE.md").read_text()
NOTEBOOK = (REPO / "LAB_NOTEBOOK.md").read_text()
KILL = (REPO / "KILL_REPORT.md").read_text()
CORPUS = LOG + STATE + NOTEBOOK + KILL


def jload(rel: str) -> dict:
    return json.loads((REPO / rel).read_text())


def sha256(rel: str) -> str:
    return hashlib.sha256((REPO / rel).read_bytes()).hexdigest()


# =====================================================================================================
# 1. Audit passes
# =====================================================================================================
_hdr = list(re.finditer(r"^## Pass (\d+[a-z]?) — (.+)$", LOG, flags=re.M))
PASSES: dict[str, dict] = {}
for _i, _m in enumerate(_hdr):
    _body = LOG[_m.end(): _hdr[_i + 1].start() if _i + 1 < len(_hdr) else len(LOG)]
    _d = re.search(r"(2026-\d\d-\d\d)", _m.group(2))
    assert _d, _m.group(0)
    PASSES[_m.group(1)] = dict(title=_m.group(2), body=_body, date=_d.group(1))
PASS_IDS = list(PASSES)
EXPECTED_IDS = [str(i) for i in range(1, 21)] + ["20b", "20c"] + [str(i) for i in range(21, 26)]
assert PASS_IDS == EXPECTED_IDS, PASS_IDS
N_PASS_ENTRIES = len(PASS_IDS)                          # 27 log entries
N_PASS_NUMBERS = len({re.match(r"\d+", p).group() for p in PASS_IDS})   # 25 pass numbers
assert (N_PASS_ENTRIES, N_PASS_NUMBERS) == (27, 25)

# verdict class per pass, asserted against a verbatim phrase of that pass
#   nogo   = not cleared;  cond = cleared subject to conditions;  go = cleared / signed off;
#   unseal = cleared a held-out unseal (pre-unseal check passed);  look = held-out single-shot result accepted;
#   admin  = administrative record (author waiver)
VERDICT = {
    "1": ("nogo", "Scope NOT signed off as written"),
    "2": ("nogo", "`Pre-CP0` is not signed off yet"),
    "3": ("go", "The auditor signs off `Pre-CP0`"),
    "4": ("nogo", "`CP0` is **not signed off**"),
    "5": ("go", "**The auditor signs off `CP0`.**"),
    "6": ("nogo", "**`CP1` is not signed off yet.**"),
    "7": ("nogo", "**Not cleared to open `VAL_DEV` at `029ea55`.**"),
    "8": ("cond", "once a document-only amendment to the pre-registration"),
    "9": ("look", "`AUDIT 2` result accepted"),
    "10": ("nogo", "**`AUDIT 3` (`VAULT_FINAL` unseal) is NOT cleared.**"),
    "11": ("nogo", "**`AUDIT 3` (`VAULT_FINAL` unseal) is NOT cleared.**"),
    "12": ("unseal", "is CLEARED from the auditor's side"),
    "13": ("look", "`AUDIT 3` is **accepted**"),
    "14": ("go", "Steers 26, 30 and 42 are **verified closed**"),
    "15": ("look", "Track 5 and Track 6-Healthy single-shot results: **accepted as computed**"),
    "16": ("admin", "marked Pass 15 Steers 43–49 as `[WAIVED — O.J.R.]`"),
    "17": ("nogo", "**Not cleared to draft the `VAL_DEV` pre-registration.**"),
    "18": ("cond", "**Partially cleared.**"),
    "19": ("nogo", "The pre-registration is not yet ready for an unlock."),
    "20": ("unseal", "is ready for O.J.R.'s written `VAL_DEV` authorisation"),
    "20b": ("nogo", "**Not cleared. Do not unlock at this commit.**"),
    "20c": ("unseal", "**Cleared. Steers 74 and 75 are closed"),
    "21": ("look", "**Verdict: `AUDIT 2` PASSED.**"),
    "22": ("nogo", "**Verdict: `AUDIT 2B` is NOT cleared at `d2b7ac8`."),
    "23": ("unseal", "is CLEARED for O.J.R.'s written authorisation"),
    "24": ("look", "**Verdict: `AUDIT 2B` PASSED.**"),
    "25": ("look", "**Verdict: `AUDIT 3` PASSED.**"),
}
assert list(VERDICT) == PASS_IDS
for _p, (_v, _phrase) in VERDICT.items():
    assert _phrase in PASSES[_p]["body"] or _phrase in PASSES[_p]["title"], (_p, _phrase)
VCOUNT = Counter(v for v, _ in VERDICT.values())

# =====================================================================================================
# 2. Steers
# =====================================================================================================
STEERS: dict[int, dict] = {}
for _p in PASS_IDS:
    for _sec in re.split(r"^### ", PASSES[_p]["body"], flags=re.M):
        if not re.match(r"(Steers|New steers?)\b", _sec.split("\n", 1)[0]):
            continue
        _ms = list(re.finditer(r"\*\*Steer (\d+) `\[(BLOCKING|WORDING)\]`", _sec))
        for _j, _m in enumerate(_ms):
            _k = int(_m.group(1))
            assert _k not in STEERS, f"steer {_k} defined twice"
            _txt = _sec[_m.start() - (2 if _sec[_m.start() - 2:_m.start()] == "- " else 0):
                        _ms[_j + 1].start() if _j + 1 < len(_ms) else len(_sec)]
            STEERS[_k] = dict(pass_=_p, tag=_m.group(2), text=_txt.lstrip("- "))
N_STEERS = len(STEERS)
assert sorted(STEERS) == list(range(1, N_STEERS + 1)), "steer numbering has gaps"
assert N_STEERS == 84

# waivers: definition line, then the AUDIT_STATE ledger
for _k, _s in STEERS.items():
    _first = _s["text"].split("\n", 1)[0]
    _s["waived"] = "→ `[WAIVED — O.J.R.]`" in _first
    _s["part_waived"] = "part `[WAIVED — O.J.R.]`" in _first


def _ids(cell: str) -> list[int]:
    out = []
    for part in cell.split(","):
        part = part.strip()
        if "–" in part:
            a, b = part.split("–")
            out += list(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


_ledger_rows = 0
for _row in re.finditer(r"^\|\s*([\d–, ]+?)\s*\|\s*(\d+[a-z]?)\s*\|([^\n]*)$", STATE, flags=re.M):
    _ledger_rows += 1
    for _k in _ids(_row.group(1)):
        assert STEERS[_k]["pass_"] == _row.group(2), (_k, STEERS[_k]["pass_"], _row.group(2))
        if "waived — O.J.R." in _row.group(3) or "`[WAIVED — O.J.R.]`" in _row.group(3):
            STEERS[_k]["waived"] = True
assert _ledger_rows >= 40
WAIVED = sorted(k for k, s in STEERS.items() if s["waived"])
PART_WAIVED = sorted(k for k, s in STEERS.items() if s["part_waived"])
assert WAIVED == [8, 43, 44, 45, 46, 47, 48, 49], WAIVED
assert PART_WAIVED == [6], PART_WAIVED

# category: keyword rules on the title (first match wins)
CATEGORY_RULES = [
    ("word", r"governance text|text points|smaller points|record keeping|correct the handoff|residual text|"
             r"documents only"),
    ("prov", r"provenance|safeguard|parity|disclose|staging|frozen commit|runner|uncommitted|un-archived|"
             r"coordinates|1 bp off"),
    ("held", r"pre-regist|before any `?VAL_DEV|held.out|\bsplit|seal|\block\b|unlock|unseal|kill criteria|kill gate|"
             r"pass rule|pass/fail|gate definition|pre-conditions|clearance"),
    ("claim", r"claim|withdraw|exceed|unsupported|run ahead|negative boundary|deviation|record says|"
              r"record does not say|release wording|do not describe|must not describe|240×|overstate|reporting rules"),
    ("ctrl", r"\bnull|control|oracle|cannot fail|calibrat"),
    ("stat", r"confound|independence|phase|significance|`q`|density|heterogen|period|sideband|amplitude|"
             r"individuals|Q4|Q1|Endpoint 3|SBS17b|p_f0"),
]
CATS = {  # key: (label, colour)  -- hues kept apart from the verdict red / amber / green
    "held": ("held-out & pre-registration", "#0072B2"),
    "stat": ("statistical inference", "#56B4E9"),
    "ctrl": ("controls & nulls", "#8C510A"),
    "prov": ("provenance & data", "#999933"),
    "claim": ("claims & reporting", "#CC79A7"),
    "word": ("wording & records", "#8A8A8A"),
}


def steer_title(text: str) -> str:
    m = re.match(r"\*\*Steer \d+ `\[\w+\]`(.*?)\*\*(.*)", text, flags=re.S)
    t = re.sub(r"^\s*→\s*`\[WAIVED — O\.J\.R\.\]`", "", m.group(1))
    t = re.sub(r"\([^)]*\)", "", t).strip(" .—:")
    rest = m.group(2).strip()
    first = rest.split("\n")[0].strip()
    first = re.split(r"(?<=\.)\s", first, maxsplit=1)[0]
    if len(t.split()) < 5 and first:
        t = (t + " " + first).strip()
    return t


for _k, _s in STEERS.items():
    _t = steer_title(_s["text"])
    _s["title"] = _t
    _s["cat"] = next((c for c, rx in CATEGORY_RULES if re.search(rx, _t, flags=re.I)), "word")
CAT_COUNT = Counter(s["cat"] for s in STEERS.values())
N_BLOCK = sum(s["tag"] == "BLOCKING" for s in STEERS.values())
N_WORD = sum(s["tag"] == "WORDING" for s in STEERS.values())
assert N_BLOCK + N_WORD == N_STEERS
STEERS_BY_PASS: dict[str, list[int]] = {p: [] for p in PASS_IDS}
for _k in sorted(STEERS):
    STEERS_BY_PASS[STEERS[_k]["pass_"]].append(_k)

# =====================================================================================================
# 3. Confirmatory ledgers (pass / fail flags from committed JSONs)
# =====================================================================================================
A2 = jload("results/audit2_valdev_summary.json")
A3 = jload("results/audit3_vault_summary.json")
assert (A2["tier1_pass_count"], A2["tier2_pass_count"]) == ("10/12", "3/9")


def _a2ok(r):
    v = r.get("PASS_ALL_5")
    return bool(v if v is not None else r.get("PASS_PRE_REG_RULE", r.get("PASS_A1_ONLY_RULE", r.get("PASS"))))


V1_VAL = {1: [], 2: [], 3: [], 4: []}
for _r in A2["tier1_arms"] + A2["tier2_arms"]:
    V1_VAL[_r["track"]].append((_r["arm"], _a2ok(_r)))
for _tf, _r in A2["falsification_F2_track3_tfs"].items():
    V1_VAL[3].append((_tf, bool(_r["replicates_F2_joint_gate_same_phase"])))
assert sum(ok for _, ok in V1_VAL[3]) == 0 and len(V1_VAL[3]) == 5
V1_VAL_FAILED = [a for t in (1, 2, 4) for a, ok in V1_VAL[t] if not ok]
assert sorted(V1_VAL_FAILED) == sorted(["HIV1_293T_WT", "cfDNA_Mono_160_175_Midpoint", "SBS18", "SBS5",
                                        "SBS4_LungNonPCAWG", "SBS40", "SBS12", "SBS4_LiverICGC"])
V1_VAULT = {1: [], 2: [], 4: []}
for _r in A3["physical_a2_arms"]:
    V1_VAULT[_r["track"]].append((_r["arm"], bool(_r["PASS_ALL_5"])))
V1_VAULT[2].append(("SHL35", bool(A3["shl35_docking_passed"])))
V1_VAULT[4].append(("1000G", bool(A3["germline_a1_only_passed"])))
for _r in A3["ojr_extension_cfdna_donors"]:
    V1_VAULT[4].append((_r["arm"], bool(_r["PASS_ALL_5"])))
assert sum(len(v) for v in V1_VAULT.values()) == 15 and all(ok for v in V1_VAULT.values() for _, ok in v)

T5 = jload("results/track5_cross_phylum_uv.json")["verdicts"]
T5_DOTS = [(f"{blk}:{k}", bool(v)) for blk in ("drosophila_primary_6mer", "celegans_primary_outside_PATC_275_6mer")
           for k, v in T5[blk].items() if isinstance(v, bool)]
assert len(T5_DOTS) == 15 and all(ok for _, ok in T5_DOTS)
T6U = jload("results/track6_unique_donors_summary.json")
assert (T6U["n_libraries_total"], T6U["n_unique_individuals"]) == (294, 278)

V2 = jload("results/v2_all_splits_summary.json")["vault_final_v1_vs_v2"]
V2_A2 = V2["a2_physical_dyad_overlays_v2"]
_TRACK_OF = lambda a: 1 if a.startswith("SBS") else 2 if a.split("_")[0] in ("PFV", "MLV", "HIV1") else 4
V2_DOTS = {1: [], 2: [], 4: []}
for _a, _x in V2["arms_v1_vs_v2"].items():
    _g = _x["v2"]["group"]
    if _g in ("Negative_Control", "Naked_Control", "Broadband_Contrast", "Exploratory_CpG"):
        continue  # controls / contrasts are not positive confirmatory tests
    _ok = bool(_x["v2"]["passes_joint_gate"]) and (bool(V2_A2[_a]["passes_joint_A2"]) if _a in V2_A2 else True)
    V2_DOTS[_TRACK_OF(_a)].append((_a, _ok))
assert V2["arms_v1_vs_v2"]["HIV1_293T_WT"]["v2"]["passes_joint_gate"] is False
V2_FAILED = [a for v in V2_DOTS.values() for a, ok in v if not ok]
assert sorted(V2_FAILED) == sorted(["SBS4_LungNonPCAWG", "SBS4_LiverICGC", "cfDNA_IH02_Mono_160_175_Midpoint",
                                    "cfDNA_IH01_Mono_160_175_Midpoint", "cfDNA_BH01_Mono_160_175_Midpoint"]), V2_FAILED
V2_RESCUED = [a for a, ok in V2_DOTS[1] if ok and V2["arms_v1_vs_v2"][a]["v2"]["group"] == "Tier2_Promoted_A1"]
assert sorted(V2_RESCUED) == ["SBS12", "SBS18", "SBS40", "SBS5"]
# the post-unblinding build bug: before (committed log, first v2 vault pass) -> after (committed JSON)
_log = (REPO / "results/logs/v2_vault_final_run.log").read_text()
_uv = re.findall(r"VF T4 UV_CPD_Cell\s+n=\s*(\d+).*?z=\s*([\d.]+) p=([\d.]+)", _log)
assert len(_uv) == 2 and "Surgical GSE119249 hg19->hg38" in _log
UV_BEFORE, UV_AFTER = float(_uv[0][1]), float(_uv[1][1])
assert UV_AFTER == V2["arms_v1_vs_v2"]["UV_CPD_Cell"]["v2"]["snr_z_f0"] and float(_uv[0][2]) > 0.05
T5V2 = jload("results/v2_track5_cross_phylum_ktwins.json")["verdicts"]
T5V2_DOTS = [(f"{blk}:{k}", bool(v)) for blk in T5V2 for k, v in T5V2[blk].items() if isinstance(v, bool)]
assert len(T5V2_DOTS) == 15 and all(ok for _, ok in T5V2_DOTS)

CR = "investigations/structural_decomposition/results/"
C21 = jload(CR + "corduroy_endpoints_val_dev.json")
C24 = jload(CR + "corduroy_endpoints_val_dev_addendum.json")
C25 = jload(CR + "corduroy_endpoints_vault_final.json")
COR = {  # arm -> {look: [(test, ok)]}
    "ep1": {"c21": [("EP1", C21["endpoint_1_pfv_wt_minus_naked"]["pass"])],
            "c25": [("EP1", C25["endpoint_1_pfv_wt_minus_naked"]["pass"])]},
    "ep2": {"c21": [("EP2", C21["endpoint_2_uv_cpd_cell_minus_naked"]["pass"])],
            "c25": [("EP2", C25["endpoint_2_uv_cpd_cell_minus_naked"]["pass"])]},
    "ep3": {"c21": [("EP3", C21["endpoint_3_sbs17b_donor_het"]["pass"])],
            "c25": [("EP3", C25["endpoint_3_sbs17b_donor_het"]["pass"])]},
    "ep4": {"c21": [("EP4", C21["endpoint_4_chem_minus_mnase_gc"]["pass"])],
            "c25": [("EP4", C25["endpoint_4_chem_minus_mnase_gc"]["pass"])]},
    "ep5": {"c21": [(a, v["exploratory_pass"]) for a, v in C21["endpoint_E_proseq_elongating"]["arms"].items()],
            "c24": [(a, v["pass"]) for a, v in C24["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"].items()],
            "c25": [(a, v["pass"]) for a, v in C25["endpoint_5_proseq"]["endpoint_5a_mapfree"]["arms"].items()]},
    "ep3b": {"c24": [("EP3b", C24["endpoint_3b_sbs17b_confound_attribution"]["pass"])],
             "c25": [("EP3b", C25["endpoint_3b_sbs17b_confound_attribution"]["pass"])]},
}
assert all(ok is True for a in COR.values() for v in a.values() for _, ok in v)
assert len(COR["ep5"]["c25"]) == 4 and len(COR["ep5"]["c24"]) == 2
_mb = {s: d["endpoint_3b_sbs17b_confound_attribution"]["model_B_tech_comp_plus_biology"]["delta_r2_het_above_A2"]
       for s, d in (("val", C24), ("vault", C25))}
assert _mb["val"] > 0.04 and _mb["vault"] < 0  # Model B did not replicate (Steer 81)

# Stage 2C: replicated-subgroup calls across all real DEV arms
_s2c = jload("investigations/unsupervised_clustering/results/pass19_biology_and_stage2c_dev.json")
_calls = [v["cluster_call"] for lvl in ("level1_donors_dev", "level2_domains_dev") for v in _s2c[lvl].values()]
N_2C = len(_calls)
N_2C_REP = sum(c == "REPLICATED_SUBGROUPS" for c in _calls)
assert (N_2C, N_2C_REP) == (35, 0)

# =====================================================================================================
# 4. Freezes (padlocks): SHA256 prefixes recomputed or parsed from the committed record
# =====================================================================================================
_lock3 = jload("splits/AUDIT3_LOCK.json")
_lock3_sha = sha256("splits/AUDIT3_LOCK.json")
_n_lock3 = sum(len(_lock3[k]) for k in ("script_sha256s", "bigwig_sha256s", "input_sha256s",
                                         "mask_decompressed_sha256s", "reference_json_sha256s"))
assert _n_lock3 == 58 and _lock3_sha in (REPO / "docs/AUDIT3_PREREGISTRATION.md").read_text()
_man2 = jload("results/audit2_valdev_input_manifest.json")
_dy2 = {e["sha256"] for e in _man2["inputs"] if e["role"] == "staged_valdev_dyads"}
assert len(_dy2) == 1
_dy2 = _dy2.pop()
assert A2["frozen_code_commit"].startswith("0cce49b")
_t56 = [sha256(p) for p in ("pilot/track5_cross_phylum_uv.py", "pilot/track6_healthy_cfdna_population.py")]
assert all(h[:8] in STATE for h in _t56)  # recorded after the run (Steer 43a)
_so_rel = "rust/corduroy-py/python/corduroy/_core.cpython-312-x86_64-linux-gnu.so"
_so_reg = re.search(r"SHA256 = ([0-9a-f]{64})", (REPO / "docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md").read_text())
_so_reg = _so_reg.group(1)
if (REPO / _so_rel).exists():
    assert sha256(_so_rel) == _so_reg, "frozen Corduroy binary changed"
_vdy = re.search(r"\b(23e5fbb2[0-9a-f]{56})\b", (REPO / "docs/CORDUROY_VAULT_FINAL_PREREGISTRATION.md").read_text())
assert _vdy  # pinned vault dyad hash (parsed, the vault file itself is not read)
LOCKS = {
    "a2": dict(lines=["0cce49b", _dy2[:8]], solid=True, kind=["git", "sha"]),
    "a3": dict(lines=[_lock3_sha[:8]], solid=True, kind=["sha"]),
    "t56pre": dict(lines=["9ed0811"], solid=True, kind=["git"]),
    "t56post": dict(lines=[_t56[0][:8]], solid=False, kind=["sha"]),
    "kt": dict(lines=["3c311a9"], solid=True, kind=["git"]),
    "c21": dict(lines=[C21["meta"]["provenance"]["lock_sha256"][:8], _so_reg[:8]], solid=True, kind=["sha", "sha"]),
    "c24": dict(lines=[C24["meta"]["provenance"]["lock_sha256"][:8]], solid=True, kind=["sha"]),
    "c25": dict(lines=[C25["meta"]["provenance"]["lock_sha256"][:8], _vdy.group(1)[:8]], solid=True,
                kind=["sha", "sha"]),
}
N_SHA_LOCKS = sum(k == "sha" for L in LOCKS.values() for k in L["kind"])

# =====================================================================================================
# 5. Evidence tokens for every comb entry (each must occur in the committed record)
# =====================================================================================================
EVIDENCE = {
    "scross": "KILLED AT CP1", "lag5": "poly(dA:dT) lag-5", "taat": "`G1.0` failed as registered",
    "m1bp": "1 bp off their symmetry centre", "xr_scout": "25-bp binning trap", "uv64": "`6-4PP 23.2` withdrawn",
    "sox2": "3/20", "tf05": "0/5", "selfper": "motif self-periodicity", "hivwd": "withdrawn without rescue",
    "deps": "deviation", "cohort": "294 libraries from 278 individuals", "ctrlnull": "controls null",
    "uncomm": "three scripts were uncommitted", "w4349": "Steers 43–49 as `[WAIVED — O.J.R.]`",
    "t6vault": "VAULT_FINAL` chromosomes chr2, chr8 and chr10", "hg19": '"hg38", None` instead of `"hg19", fast_lo`',
    "reread": "VAL_DEV` (`f1484c3`, `766b81a`) and `VAULT_FINAL` (`eb6ae29`, `b42b8cd`) are **SPENT**",
    "q2": "Withdraw the unsupported `Q2`", "xr": "XR-seq half of 5: **withdrawn as stated.**",
    "q1fpr": "14–25% of pure-null replicates", "eg4": "eG4 candidate withdrawn", "q4": "Q4` stays deferred",
    "qadj": "`q` and `q_adj` remain excluded", "s17": "Within-donor density gives 0 and 2 qualifying donors",
    "abort": "aborted read of `VAL_DEV` occurred at `16b236e`", "dmin": "1,016,973",
    "ep5b": "`EP5b` dropped as confirmatory gate", "modelb": "adds nothing beyond A2",
    "paused": "must not describe the Paused subsets as a negative control", "s82": "Steer 82",
    "fresh": "FRESHLY BLIND & LOCKED",
}
for _k, _tok in EVIDENCE.items():
    assert _tok in CORPUS, (_k, _tok)

# =====================================================================================================
# 6. Layout model (millimetres; y measured downwards from the top of the drawing area)
# =====================================================================================================
W = fs.W_MM
X0, X1 = 15.5, 177.5               # column grid
COLS = ["sandbox", "audit1", "val", "vault", "post"]
COL_TITLE = {"sandbox": ("SANDBOX", "open climbing on DEV"), "audit1": ("AUDIT 1", "read-only GO gate"),
             "val": ("VAL_DEV", "one locked look"), "vault": ("VAULT_FINAL", "one look, then spent"),
             "post": ("Merge", "post-promotion")}
SLOT_P, SLOT_L, DOT_DX, PAD = 5.15, 4.1, 1.18, 1.1
R_PASS = 1.85
SQ, SQG, NCOL_W = 1.2, 0.27, 3        # waffle square, gap, squares per row
LEVEL_H = 2.7
FS_ARM, FS_COMB, FS_TINY = 5.9, 5.7, 5.0
FS_LANE = 6.6

LANES = [
    dict(key="v1", title="1 · weft-phase v1.0.0 — rotational phasing atlas, Tracks 1–4",
         cols={"sandbox": ["P1", "P2", "P3", "P4", "P5", "P6"], "audit1": ["P7", "P8"],
               "val": ["La2", "Kv1val", "P9"], "vault": ["P10", "P11", "P12", "La3", "Kv1vault", "P13"],
               "post": ["P14"]}),
    dict(key="t56", title="2 · Pre-registered additions — Track 5 (fly, worm UV) and Track 6 (healthy plasma)",
         cols={"sandbox": ["Lt56pre"], "audit1": [], "val": [], "vault": ["Kt56", "Lt56post", "P15"],
               "post": ["P16"]}),
    dict(key="kt", title="3 · weft-phase v1.1.0 — 1:8 K-twins estimator re-run (author-authorised, no audit pass)",
         cols={"sandbox": [], "audit1": ["N"], "val": ["Kktval"], "vault": ["Lkt", "Kktvault"], "post": []}),
    dict(key="cor", title="4 · Corduroy Rust engine — translational positioning and structural decomposition",
         cols={"sandbox": [], "audit1": ["P17", "P18", "P19", "P20", "Mabort", "P20b", "P20c"],
               "val": ["Lc21", "Kc21", "P21", "P22", "P23", "Lc24", "Kc24", "P24"],
               "vault": ["Lc25", "Kc25", "P25"], "post": []}),
]

# arms: (lane, id, label, level, branch-ref, end-ref, style, end)
#   refs are ("x", mm) | ("col0", col) | (token, dx);  end in {"spine", "red", "orange", "grey", None}
ARMS = {
    "v1": [
        dict(id="t1", label="Track 1 · somatic signatures vs dyads (Claim A)", level=5, b=("colx", "sandbox", 0.6),
             e="spine", style="solid"),
        dict(id="t2", label="Track 2 · PFV, MLV, HIV-1 integration", level=3, b=("P6", 2.9), e="spine", style="solid"),
        dict(id="t3", label="Track 3 · 20 TFs (exploratory)", level=2, lx=("P7", 1.8), b=("P6", 3.9), e=("Kv1val", "end"),
             style="dash", end="red"),
        dict(id="t4", label="Track 4 · UV damage, plasma cfDNA, germline", level=1, lx=("P7", 1.8), b=("P6", 4.9), e="spine",
             style="solid"),
    ],
    "t56": [
        dict(id="t5", label="Track 5 · cross-phylum UV damage, fly and worm", level=2, b=("Lt56pre", 1.6), e="spine",
             style="solid"),
        dict(id="t6", label="Track 6 · healthy plasma, 278 individuals (descriptive endpoint)", level=1,
             b=("Lt56pre", 2.6), e="spine", style="solid"),
    ],
    "kt": [
        dict(id="k1", label="Track 1 re-run", level=5, b=("colx", "sandbox", 0.6), e="spine", style="solid"),
        dict(id="k2", label="Track 2 re-run", level=4, b=("colx", "sandbox", 1.6), e="spine", style="solid"),
        dict(id="k4", label="Track 4 re-run (UV, plasma, germline)", level=3, b=("colx", "sandbox", 2.6),
             e="spine", style="solid"),
        dict(id="k5", label="Track 5 re-run", level=2, b=("colx", "sandbox", 3.6), e="spine", style="solid"),
        dict(id="k6", label="Track 6 re-run (descriptive)", level=1, b=("colx", "sandbox", 4.6), e="spine",
             style="solid"),
    ],
    "cor": [
        dict(id="ep1", label="EP1 · PFV integration, cells − naked DNA", level=8, b=("colx", "sandbox", 0.6),
             e="spine", style="solid"),
        dict(id="ep2", label="EP2 · UV CPD damage, cells − naked DNA", level=7, b=("colx", "sandbox", 1.6),
             e="spine", style="solid"),
        dict(id="ep3", label="EP3 · SBS17b donor heterogeneity", level=6, b=("colx", "sandbox", 2.6), e="spine",
             style="solid"),
        dict(id="ep4", label="EP4 · chemical − MNase dyads, GC isochores", level=5, b=("colx", "sandbox", 3.6),
             e="spine", style="solid"),
        dict(id="ep5", label="EP5a / E · elongating Pol II (PRO-seq)", level=4, b=("colx", "sandbox", 4.6),
             e="spine", style="solid"),
        dict(id="ep3b", label="EP3b", level=3, b=("P22", -1.2), e="spine", style="solid"),
    ],
}
# twigs: short unlabelled dead ends named in the comb  (lane, at-token, dx, level, style, end, comb-id)
TWIGS = {
    "v1": [("P6", -1.6, 4, "solid", "red", "scross"), ("P6", 0.0, 3, "solid", "red", "taat"),
           ("P5", -0.6, 2, "dash", "grey", "xr_scout")],
    "t56": [],
    "kt": [],
    "cor": [("P17", -1.9, 3, "dash", "orange", "q2"), ("P17", 0.2, 2, "dash", "orange", "xr"),
            ("P18", -1.4, 1, "dash", "red", "q1"), ("P18", 0.6, 3, "dash", "red", "eg4"),
            ("P19", -1.7, 2, "dash", "orange", "q4"), ("P19", 0.0, 1, "dash", "orange", "qadj"),
            ("P19", 1.6, 3, "dash", "red", "s2c"), ("P20", -0.6, 2, "dash", "orange", "s17"),
            ("P23", 0.0, 2, "dash", "grey", "ep5b")],
}
# markers sitting on a long arm (claim withdrawn / narrowed while the arm continues)
ONARM = {
    "v1": [("t4", "P7", -1.0, "orange", "uv64"), ("t3", "P7", 1.0, "orange", "sox2")],
    "t56": [("t5", "P15", -1.6, "orange", "ctrlnull"), ("t6", "P15", 0.2, "orange", "cohort")],
    "kt": [],
    "cor": [("ep3b", "P24", 0.0, "orange", "modelb"), ("ep5", "P24", 1.6, "orange", "paused")],
}
# ledgers: look token -> {arm id: [(test, ok), ...]}
LEDGER = {
    "Kv1val": {"t1": V1_VAL[1], "t2": V1_VAL[2], "t3": V1_VAL[3], "t4": V1_VAL[4]},
    "Kv1vault": {"t1": V1_VAULT[1], "t2": V1_VAULT[2], "t4": V1_VAULT[4]},
    "Kt56": {"t5": T5_DOTS},
    "Kktval": {},
    "Kktvault": {"k1": V2_DOTS[1], "k2": V2_DOTS[2], "k4": V2_DOTS[4], "k5": T5V2_DOTS},
    "Kc21": {a: COR[a]["c21"] for a in ("ep1", "ep2", "ep3", "ep4", "ep5")},
    "Kc24": {a: COR[a]["c24"] for a in ("ep5", "ep3b")},
    "Kc25": {a: COR[a]["c25"] for a in ("ep1", "ep2", "ep3", "ep4", "ep5", "ep3b")},
}
BEFORE_AFTER = {("Kktvault", "k4", "UV_CPD_Cell")}  # the post-unblinding fix, drawn as open-red -> filled

# comb entries: (lane, anchor, kind, text, evidence ids)
#   kind: red / orange / grey (dead ends), bug (coordinate / build / provenance error), waive, seal
COMB = {
    "v1": [
        ("tw:scross", "red", "S_cross killed at CP1: lag-5 poly(dA:dT) drift", ["scross", "lag5"]),
        ("tw:taat", "red", "TA–AT single-channel spike: G1.0 not met", ["taat"]),
        ("P6+1.1", "bug", "HeLa dyads −1 bp off centre, re-staged (Steer 19)", ["m1bp"]),
        ("tw:xr_scout", "grey", "XR-seq: 25-bp bins alias 10.3 bp, never run", ["xr_scout"]),
        ("oa:uv64", "orange", "UV 6-4PP ‘23.2×’ withdrawn (Steer 22)", ["uv64"]),
        ("oa:sox2", "orange", "SOX2 pioneers 3/20, not 4/20 (Steer 26)", ["sox2"]),
        ("t3end", "red", "20 TFs: 0/5 replicate, motif self-periodicity", ["tf05", "selfper"]),
        ("dot:t2:HIV1_293T_WT", "red",
         f"HIV-1, cfDNA mono, {sum(a.startswith('SBS') for a in V1_VAL_FAILED)} Tier-2 SBS retired", ["hivwd"]),
    ],
    "t56": [
        ("Lt56post", "bug", "Uncommitted runners; SHA256 recorded later (Steer 43)", ["uncomm"]),
        ("oa:cohort", "orange", f"Cohort: {T6U['n_libraries_total']} libraries = {T6U['n_unique_individuals']} "
                                f"individuals (Steer 44)", ["cohort"]),
        ("oa:ctrlnull", "orange", "‘Controls null’ qualified (Steers 45–46)", ["ctrlnull", "deps"]),
        ("P16", "waive", "Steers 43–49 waived by O.J.R. (Pass 16)", ["w4349"]),
        ("Kt56", "seal", "Track 6 read new donors on vault chr2, 8, 10", ["t6vault"]),
    ],
    "kt": [
        ("Kktval", "seal", "VAL_DEV re-read for the K-twins benchmark", ["reread"]),
        ("Kktvault-1.6", "seal", "VAULT_FINAL re-read after spend", ["reread"]),
        ("ba:UV_CPD_Cell", "bug", f"GSE119249 built on hg38 not hg19: UV z {UV_BEFORE:.2f} → {UV_AFTER:.2f}",
         ["hg19"]),
        ("dot:k1:SBS4_LiverICGC", "red", "SBS4 lung, liver: dyad overlay null", []),
        ("dot:k4:cfDNA_BH01_Mono_160_175_Midpoint", "red", "cfDNA mono: dyad overlay R_nb < 2", []),
    ],
    "cor": [
        ("tw:q2", "orange", "Q2 3′SS/5′SS offsets withdrawn", ["q2"]),
        ("tw:xr", "orange", "XR-seq: 25-bp bins, no rotation", ["xr"]),
        ("tw:q1", "red", "Q1 labels: 14–25% false calls on nulls", ["q1fpr"]),
        ("tw:eg4", "red", "eG4 / PQS null at mask radius 18–20", ["eg4"]),
        ("tw:q4", "orange", "Q4 SHL fit: mixture oracle false calls", ["q4"]),
        ("tw:qadj", "orange", "Incoherent q / q_adj excluded", ["qadj"]),
        ("tw:s2c", "red", f"Stage 2C: {N_2C_REP}/{N_2C} replicated subgroups", []),
        ("tw:s17", "orange", "SBS17b density gradient withdrawn (Steer 64)", ["s17"]),
        ("Mabort", "bug", "D_min / sort fix: 1,016,973 → 876,926 dyads, 0 read", ["abort", "dmin"]),
        ("tw:ep5b", "grey", "EP5b dyad overlay dropped (Steer 77)", ["ep5b"]),
        ("oa:modelb", "orange", "‘Model B adds nothing’ withdrawn (Steer 81)", ["modelb"]),
        ("oa:paused", "orange", "Paused PRO-seq not a control (Steers 82–83)", ["paused", "s82"]),
        ("Lc21-1.0", "seal", "Re-sealed for new endpoints, same chromosomes", ["fresh"]),
    ],
}
for _lane in COMB.values():
    for _a, _k, _t, _ev in _lane:
        for _e in _ev:
            assert _e in EVIDENCE


# --- text measurement ---------------------------------------------------------------------------------
_mfig = plt.figure(figsize=(7, 2), dpi=300)
_mr = _mfig.canvas.get_renderer()
_probe = _mfig.text(0, 0, "")


def tw(s: str, size: float, weight: str = "normal", style: str = "normal") -> float:
    _probe.set_text(s)
    _probe.set_fontsize(size)
    _probe.set_fontweight(weight)
    _probe.set_fontstyle(style)
    return _probe.get_window_extent(_mr).width / 300 * 25.4


# --- horizontal model: slot widths per token ----------------------------------------------------------
def look_width(tok: str) -> float:
    n = max([len(v) for v in LEDGER.get(tok, {}).values()] + [1])
    extra = 1.6 * sum(1 for (t, _, _) in BEFORE_AFTER if t == tok)
    return n * DOT_DX + 1.2 + extra


def slot_w(tok: str) -> float:
    if tok.startswith("P") or tok == "N":
        return SLOT_P
    if tok.startswith("L"):
        return SLOT_L + (1.6 if len(LOCKS[tok[1:]]["lines"]) > 1 else 0.0)
    if tok.startswith("K"):
        return look_width(tok)
    if tok.startswith("M"):
        return 2.6
    raise ValueError(tok)


need = {c: max(sum(slot_w(t) for t in L["cols"][c]) for L in LANES) + 2 * PAD for c in COLS}
need["post"] = max(need["post"], 13.0)
extra = (X1 - X0) - sum(need.values())
assert extra > 0, f"column grid overflows by {-extra:.1f} mm"
weights = {"sandbox": 0.35, "audit1": 0.2, "val": 0.15, "vault": 0.15, "post": 0.15}
COLX = {}
_x = X0
for c in COLS:
    w = need[c] + extra * weights[c]
    COLX[c] = (_x, _x + w)
    _x += w
SPINE_X = COLX["post"][1] - 4.0

POS = {L["key"]: {} for L in LANES}   # token -> (x_left, x_center, x_right)
for L in LANES:
    for c in COLS:
        toks = L["cols"][c]
        tot = sum(slot_w(t) for t in toks)
        x = COLX[c][0] + PAD + (0 if c != "post" else 0.0)
        if c in ("val", "vault") and L["key"] != "cor":
            x = COLX[c][1] - PAD - tot   # right-align short sequences so looks sit just before the next stage
        for t in toks:
            w = slot_w(t)
            POS[L["key"]][t] = (x, x + w / 2, x + w)
            x += w


def xref(lane: str, ref) -> float:
    if isinstance(ref, (int, float)):
        return float(ref)
    if ref[0] == "colx":
        return COLX[ref[1]][0] + ref[2]
    tok, dx = ref
    if dx == "end":
        return POS[lane][tok][2] - 0.4
    return POS[lane][tok][1] + dx


# =====================================================================================================
# 7. Vertical model
# =====================================================================================================
def lane_levels(key: str) -> int:
    lv = [a["level"] for a in ARMS[key]] + [t[2] for t in TWIGS[key]]
    return max(lv) if lv else 1


def waffle_rows(key: str) -> int:
    ps = [t[1:] for L in LANES if L["key"] == key for c in COLS for t in L["cols"][c] if t.startswith("P")]
    rows = [int(np.ceil(len(STEERS_BY_PASS[p]) / NCOL_W)) for p in ps]
    return max(rows + [0])


# =====================================================================================================
# 8. Drawing primitives
# =====================================================================================================
VSTYLE = {  # face, edge, text colour, ring
    "nogo": (fs.FAIL, fs.FAIL, "white", False), "cond": (fs.AMBER, fs.AMBER, fs.INK, False),
    "go": (fs.GREEN, fs.GREEN, "white", False), "unseal": (fs.GREEN, fs.GREEN, "white", True),
    "look": (fs.INK, fs.INK, "white", True), "admin": ("#BDBDBD", "#9E9E9E", fs.INK, False),
}
VNAME = {"nogo": "NO-GO", "cond": "conditional GO", "go": "GO", "unseal": "GO for an unseal",
         "look": "held-out run accepted", "admin": "waiver record"}
ARM_C = "#6B6B6B"
BUG_C = "#6A3D9A"


def draw_pass(ax, x, y, pid):
    v = VERDICT[pid][0]
    fc, ec, tc, ring = VSTYLE[v]
    if ring:
        ax.add_patch(Circle((x, y), R_PASS + 0.55, fc="white", ec=fs.GREEN if v == "look" else fs.INK, lw=0.7,
                            zorder=6))
    ax.add_patch(Circle((x, y), R_PASS, fc=fc, ec=ec, lw=0.6, zorder=7))
    ax.text(x, y - 0.05, pid, fontsize=4.9 if len(pid) < 3 else 4.3, fontweight="bold", color=tc, ha="center",
            va="center", zorder=8, gid="inner")


def draw_waffle(ax, x, ytop, pid):
    ks = STEERS_BY_PASS[pid]
    n = len(ks)
    ncol = min(NCOL_W, n) if n else 1
    w = ncol * SQ + (ncol - 1) * SQG
    for i, k in enumerate(ks):
        r, c = divmod(i, NCOL_W)
        sx = x - w / 2 + c * (SQ + SQG)
        sy = ytop + r * (SQ + SQG)
        col = CATS[STEERS[k]["cat"]][1]
        if STEERS[k]["tag"] == "BLOCKING":
            ax.add_patch(Rectangle((sx, sy), SQ, SQ, fc=col, ec=col, lw=0.3, zorder=5))
        else:
            ax.add_patch(Rectangle((sx + 0.18, sy + 0.18), SQ - 0.36, SQ - 0.36, fc="white", ec=col, lw=0.85,
                                   zorder=5))
        if STEERS[k]["waived"]:
            ax.add_patch(Circle((sx + SQ / 2, sy + SQ / 2), 0.27, fc="black", ec="none", zorder=6))
        elif STEERS[k]["part_waived"]:
            ax.add_patch(Circle((sx + SQ / 2, sy + SQ / 2), 0.27, fc="white", ec="black", lw=0.5, zorder=6))


def padlock(ax, x, y, solid=True, s=1.0):
    bw, bh = 1.7 * s, 1.35 * s
    ax.add_patch(Arc((x, y - bh / 2 + 0.05), 1.05 * s, 1.5 * s, theta1=180, theta2=360, lw=0.75, color=fs.INK,
                     zorder=8, ls="-" if solid else (0, (1.2, 0.8))))
    ax.add_patch(FancyBboxPatch((x - bw / 2, y - bh / 2), bw, bh, boxstyle="round,pad=0,rounding_size=0.18",
                                fc=fs.INK if solid else "white", ec=fs.INK, lw=0.6, zorder=8,
                                ls="-" if solid else (0, (1.2, 0.8))))
    ax.add_patch(Circle((x, y - 0.02), 0.2 * s, fc="white" if solid else fs.INK, ec="none", zorder=9))


def xmark(ax, x, y, col, s=0.8, lw=1.1, z=9):
    ax.plot([x - s, x + s], [y - s, y + s], color=col, lw=lw, solid_capstyle="round", zorder=z)
    ax.plot([x - s, x + s], [y + s, y - s], color=col, lw=lw, solid_capstyle="round", zorder=z)


def end_glyph(ax, x, y, kind, s=0.8):
    if kind in ("red", "orange"):
        ax.add_patch(Circle((x, y), s * 1.05, fc="white", ec="none", zorder=8.5))
        xmark(ax, x, y, fs.FAIL if kind == "red" else fs.AMBER, s=s * 0.78)
    elif kind == "grey":
        ax.add_patch(Circle((x, y), s * 0.72, fc="white", ec="#8F8F8F", lw=0.9, zorder=9))
    elif kind == "bug":
        ax.add_patch(Polygon([(x, y + s), (x + s * 0.8, y), (x, y - s), (x - s * 0.8, y)], closed=True, fc=BUG_C,
                             ec="none", zorder=9))
    elif kind == "waive":
        ax.add_patch(Rectangle((x - s * 0.65, y - s * 0.65), 1.3 * s, 1.3 * s, fc="white", ec=fs.INK, lw=0.6,
                               zorder=9))
        ax.add_patch(Circle((x, y), 0.3 * s, fc="black", ec="none", zorder=10))
    elif kind == "seal":
        ax.add_patch(Rectangle((x - s * 0.95, y - s * 0.5), 1.9 * s, 1.0 * s, fc=fs.INK, ec="none", zorder=9))
        ax.add_patch(Circle((x, y), 0.36 * s, fc="white", ec=fs.INK, lw=0.4, zorder=10))
    else:
        raise ValueError(kind)


def dot(ax, x, y, ok, r=0.47):
    if ok:
        ax.add_patch(Circle((x, y), r, fc=fs.GREEN, ec="white", lw=0.25, zorder=9))
    else:
        ax.add_patch(Circle((x, y), r * 0.9, fc="white", ec=fs.FAIL, lw=0.8, zorder=9))


# =====================================================================================================
# 9. Comb placement (greedy, de-collided with measured text widths)
# =====================================================================================================
ROW_H = 2.3


def place_comb(items, xmin, xmax, gap=0.9, cluster_gap=10.0, minrow=lambda span: 0):
    """Tidy comb. items: list of (x_anchor, kind, text).
    Returns list of (x_anchor, kind, text, row, side, x_edge, x_text_end).

    Teeth closer than ``cluster_gap`` form a cluster. Within a cluster the left part hangs a stack of labels
    right-aligned just left of its leftmost tooth (leftmost item shallowest) and the right part a stack
    left-aligned just right of its rightmost tooth (rightmost item shallowest); each tooth drops to its row
    and turns along a short horizontal leader, so no leader crosses a tooth inside a cluster. Stacks are then
    packed as blocks: a block whose extent covers another block's tooth must sit deeper, and blocks that
    overlap horizontally may not share rows. All cluster splits are searched; the shallowest layout wins."""
    import itertools
    items = sorted(items, key=lambda t: t[0])
    xs = [t[0] for t in items]
    assert all(b - a >= 0.7 for a, b in zip(xs, xs[1:])), f"comb teeth too close: {xs}"
    w = [tw(t[2], FS_COMB) + 0.4 for t in items]
    clusters, cur = [], [0]
    for i in range(1, len(items)):
        if xs[i] - xs[i - 1] <= cluster_gap:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    if items:
        clusters.append(cur)

    def blocks_for(cl, split):
        left, right = cl[:split], cl[split:]
        out = []
        if left:
            eL = xs[left[0]] - 1.2
            out.append(dict(items=left, side="L", edge=eL, span=(eL - max(w[i] for i in left), xs[left[-1]]),
                            local={i: r for r, i in enumerate(left)}))
        if right:
            eR = xs[right[-1]] + 1.2
            out.append(dict(items=right, side="R", edge=eR, span=(xs[right[0]], eR + max(w[i] for i in right)),
                            local={i: r for r, i in enumerate(reversed(right))}))
        return out

    options = []
    for cl in clusters:
        opts = []
        for split in range(len(cl) + 1):
            bl = blocks_for(cl, split)
            if all(b["span"][0] >= xmin and b["span"][1] <= xmax for b in bl):
                opts.append(bl)
        assert opts, f"comb cluster cannot fit: {[items[i][2] for i in cl]}"
        options.append(opts)
    best = None
    for combo in itertools.product(*options):
        blocks = [dict(b, cl=ci) for ci, bl in enumerate(combo) for b in bl]
        n = len(blocks)
        teeth = [[xs[i] for i in b["items"]] for b in blocks]
        deeper = {a: {b for b in range(n) if blocks[b]["cl"] != blocks[a]["cl"] and any(blocks[a]["span"][0] - gap <= t <= blocks[a]["span"][1]
                                                              + gap for t in teeth[b])} for a in range(n)}
        if any(a in deeper[b] for a in range(n) for b in deeper[a]):
            continue
        ok = False
        for _ in range(n * n + 2):
            off, state, bad = {}, {}, False

            def depth(a):
                nonlocal bad
                if state.get(a) == 1:
                    bad = True
                    return 0
                if a in off:
                    return off[a]
                state[a] = 1
                off[a] = max([depth(b) + len(blocks[b]["items"]) for b in deeper[a]] + [minrow(blocks[a]["span"])])
                state[a] = 2
                return off[a]

            for a in range(n):
                depth(a)
            if bad:
                break
            clash = next(((a, b) for a in range(n) for b in range(a + 1, n)
                          if blocks[a]["cl"] != blocks[b]["cl"] and not (blocks[a]["span"][1] + gap < blocks[b]["span"][0]
                                  or blocks[b]["span"][1] + gap < blocks[a]["span"][0])
                          and not (off[a] + len(blocks[a]["items"]) <= off[b]
                                   or off[b] + len(blocks[b]["items"]) <= off[a])), None)
            if clash is None:
                ok = True
                break
            a, b = clash
            deeper[b].add(a)
        if not ok:
            continue
        depth_tot = max(off[a] + len(blocks[a]["items"]) for a in range(n))
        if best is None or depth_tot < best[0]:
            best = (depth_tot, blocks, dict(off))
    assert best, f"comb cannot be laid out: {[(round(x, 1), round(ww, 1)) for x, ww in zip(xs, w)]} {[len(o) for o in options]}"
    _, blocks, off = best
    out = []
    for a, b in enumerate(blocks):
        for i in b["items"]:
            out.append((xs[i], items[i][1], items[i][2], off[a] + b["local"][i], b["side"], b["edge"],
                        b["edge"] - w[i] if b["side"] == "L" else b["edge"] + w[i]))
    return out


# =====================================================================================================
# 10. Build the figure
# =====================================================================================================
LEG_TITLE = "Repository Process Diagram | Research, audit and split timeline."
_cat_counts = "; ".join(f"{CATS[c][0]} {CAT_COUNT[c]}" for c in CATS)
LEG = [
    "Repository documentation only, never part of the paper. Every mark is parsed, with asserted counts, from the "
    "committed audit log, steer ledger, notebook and result files. Gemini Neon built the methods under O.J.R.'s "
    "direction; Claude Fable 5.2 audited each pass read-only.",
    "a) Lanes and stages. Each lane is one line of work, read left to right through the stage columns (open DEV "
    "development, read-only audit gate, single VAL_DEV look, single VAULT_FINAL look) into the merge spine. Lane 3 "
    "had no external audit pass (dashed ring).",
    f"b) Passes and steers. Circles are the {N_PASS_ENTRIES} audit-log entries ({N_PASS_NUMBERS} numbered passes "
    f"plus sub-passes 20b and 20c), coloured by verdict as keyed. The waffle under each circle holds the steers it "
    f"raised ({N_STEERS} in all): filled square blocking, outlined square wording, black centre dot waived by "
    f"O.J.R., white centre dot partly waived; hue is a keyword-rule category.",
    "c) Arms and dead ends. Lines above a rail are investigation arms (solid confirmatory, dashed exploratory); "
    "short twigs are branches that ended. Red cross: failed on the data; orange cross: claim withdrawn or narrowed "
    "after audit; grey ring: dropped or never run. The comb below each rail names every dead end, withdrawn claim "
    "and error fix (purple diamond), with before → after values.",
    "d) Tests and freezes. Beads on an arm at a locked look are its pre-specified tests from the committed result "
    "files (filled green passed, open red failed); the one fix made after unblinding is drawn open red → filled. "
    "Padlocks give the first eight characters of each freeze's SHA256 hash or git commit; a dashed padlock is a hash "
    "recorded only after the run.",
    "e) Seal lanes. Bars under each rail show the DEV, VAL_DEV and VAULT_FINAL chromosome tiers: DEV open, held-out "
    "tiers hatched while sealed, a white dot at each look, then black once spent. A white dot on a black bar is a "
    "disclosed re-read of a spent tier. All lanes share one human chromosome split, so their held-out results are "
    "not independent of each other.",
]

COMB_BASE = 2.5   # centre of comb row 0 below the rail (mm); rows step by ROW_H


def obstacles(k):
    """Marks hanging below lane k's rail: (x0, x1, depth below rail) for circles, waffles and hash prefixes."""
    L = next(L for L in LANES if L["key"] == k)
    out = []
    for c in COLS:
        for t in L["cols"][c]:
            xl, xc, xr = POS[k][t]
            if t.startswith("P"):
                ring = 0.55 if VSTYLE[VERDICT[t[1:]][0]][3] else 0.0
                out.append((xc - R_PASS - ring - 0.3, xc + R_PASS + ring + 0.3, R_PASS + ring + 0.5))
                n = len(STEERS_BY_PASS[t[1:]])
                if n:
                    rows = int(np.ceil(n / NCOL_W))
                    ww = min(NCOL_W, n) * SQ + (min(NCOL_W, n) - 1) * SQG
                    out.append((xc - ww / 2 - 0.3, xc + ww / 2 + 0.3, R_PASS + 1.1 + rows * (SQ + SQG)))
            elif t.startswith("L"):
                nl = len(LOCKS[t[1:]]["lines"])
                out.append((xc - 0.9 * nl - 0.4, xc + 0.9 * nl + 0.4, 1.7 + tw("0cce49b8", FS_TINY) + 0.3))
            elif t == "N":
                out.append((xc - R_PASS - 0.3, xc + R_PASS + 0.3, R_PASS + 0.5))
    return out


def floor_dy(obs, x0, x1):
    return max([d for (a, b, d) in obs if a <= x1 + 0.5 and b >= x0 - 0.5] + [1.0])


def minrow_fn(obs):
    return lambda span: max(0, int(np.ceil((floor_dy(obs, *span) + 1.15 - COMB_BASE) / ROW_H - 1e-9)))


lane_geo = {}
y = 29.6   # top of first lane (below header and key)
for L in LANES:
    k = L["key"]
    g = {}
    g["title"] = y
    g["arm_top"] = y + 4.4
    g["rail"] = g["arm_top"] + lane_levels(k) * LEVEL_H + 2.3
    g["waf_top"] = g["rail"] + R_PASS + 1.1
    lane_geo[k] = g

# --- resolve comb anchors, place combs, finish vertical layout ----------------------------------------
TWIG_X = {}
for L in LANES:
    k = L["key"]
    for (tok, dx, lev, sty, kind, cid) in TWIGS[k]:
        TWIG_X[(k, cid)] = POS[k][tok][1] + dx
ONARM_X = {}
for L in LANES:
    k = L["key"]
    for (arm, tok, dx, kind, cid) in ONARM[k]:
        ONARM_X[(k, cid)] = POS[k][tok][1] + dx


def ledger_positions(lane):
    """(look, arm, test) -> x for every bead."""
    out = {}
    for tok, arms in LEDGER.items():
        if tok not in POS[lane]:
            continue
        x0 = POS[lane][tok][0] + 0.6
        for arm, tests in arms.items():
            x = x0 + DOT_DX / 2
            for name, ok in tests:
                if (tok, arm, name) in BEFORE_AFTER:
                    out[(tok, arm, name + ":before")] = x
                    x += 1.6
                out[(tok, arm, name)] = x
                x += DOT_DX
    return out


LEDGER_X = {L["key"]: ledger_positions(L["key"]) for L in LANES}


def anchor_x(lane, a):
    if a.startswith("tw:"):
        return TWIG_X[(lane, a[3:])]
    if a.startswith("oa:"):
        return ONARM_X[(lane, a[3:])]
    if a.startswith("ba:"):
        tok = next(t for (t, ar, n) in BEFORE_AFTER if n == a[3:])
        arm = next(ar for (t, ar, n) in BEFORE_AFTER if n == a[3:])
        return LEDGER_X[lane][(tok, arm, a[3:] + ":before")]
    if a.startswith("dot:"):
        _, arm, name = a.split(":", 2)
        return next(v for (t, ar, n), v in LEDGER_X[lane].items() if ar == arm and n == name)
    if a == "t3end":
        return xref(lane, ARMS[lane][2]["e"]) + 0.9
    m = re.match(r"([A-Za-z0-9]+?)([+-][\d.]+)?$", a)
    tok, dx = m.group(1), float(m.group(2) or 0)
    if tok in POS[lane]:
        return POS[lane][tok][1] + dx
    return POS[lane]["P" + tok][1] + dx if "P" + tok in POS[lane] else float(tok)


PLACED = {}
OBS = {}
for i, L in enumerate(LANES):
    k = L["key"]
    g = lane_geo[k]
    if i > 0:  # shift this lane down to follow the previous one
        prev = lane_geo[LANES[i - 1]["key"]]
        shift = prev["bottom"] + 2.6 - g["title"]
        for key in ("title", "arm_top", "rail", "waf_top"):
            g[key] += shift
    OBS[k] = obstacles(k)
    items = [(anchor_x(k, a), kind, text) for a, kind, text, _ in COMB[k]]
    PLACED[k] = place_comb(items, 2.0, SPINE_X - 1.2, minrow=minrow_fn(OBS[k]))
    nrows = (max(p[3] for p in PLACED[k]) + 1) if PLACED[k] else 0
    content = max([d for (_, _, d) in OBS[k]] + [COMB_BASE + (nrows - 1) * ROW_H + 1.15 if nrows else 0])
    g["seal_top"] = g["rail"] + content + 0.9
    g["bottom"] = g["seal_top"] + 3 * 1.75
HD = lane_geo[LANES[-1]["key"]]["bottom"] + 3.6
LEG_H_IN = fs.legend_height(LEG_TITLE, LEG)
H_IN = HD * fs.MM + LEG_H_IN + 0.06
fig = plt.figure(figsize=(fs.FIG_W, H_IN), dpi=300)
ax = fig.add_axes([0, 1 - HD * fs.MM / H_IN, 1, HD * fs.MM / H_IN])
ax.set_xlim(0, W)
ax.set_ylim(HD, 0)   # y downwards, millimetres
ax.axis("off")

# --- column bands and headers -------------------------------------------------------------------------
for j, c in enumerate(COLS):
    x0, x1 = COLX[c]
    ax.add_patch(Rectangle((x0, 1.0), x1 - x0, HD - 1.5, fc="#F4F4F4" if j % 2 == 0 else "white", ec="none",
                           zorder=0))
    t1, t2 = COL_TITLE[c]
    ax.text((x0 + x1) / 2, 3.6, t1, fontsize=fs.AX, fontweight="bold", ha="center", va="baseline")
    ax.text((x0 + x1) / 2, 6.6, t2, fontsize=fs.SMALL, style="italic", ha="center", va="baseline", color="#444444")

# --- key ----------------------------------------------------------------------------------------------
KY = [10.5, 14.3, 18.1, 21.9, 25.7]
KX0, KIND = 2.2, 21.0   # row label x, item start x


def key_text(x, y, s, size=FS_ARM, **kw):
    ax.text(x, y, s, fontsize=size, va="center", ha="left", **kw)
    return x + tw(s, size, kw.get("fontweight", "normal"), kw.get("style", "normal"))


def key_row(i, label):
    key_text(KX0, KY[i], label, fontweight="bold")
    return KIND


def key_end(x, i):
    assert x < W - 1.5, f"key row {i + 1} overflows ({x:.1f} mm)"


ax.add_patch(Rectangle((1.0, 8.4), W - 2.0, 19.3, fc="white", ec="#D0D0D0", lw=0.4, zorder=0.5))
x = key_row(0, "Audit passes")
for v in ("nogo", "cond", "go", "unseal", "look", "admin"):
    fc, ec, tc, ring = VSTYLE[v]
    if ring:
        x += 0.5
        ax.add_patch(Circle((x + 1.2, KY[0]), 1.25 + 0.4, fc="white", ec=fs.GREEN if v == "look" else fs.INK,
                            lw=0.6, zorder=6))
    ax.add_patch(Circle((x + 1.2, KY[0]), 1.25, fc=fc, ec=ec, lw=0.5, zorder=7))
    x = key_text(x + 3.0, KY[0], f"{VNAME[v]} ({VCOUNT[v]})") + 2.2
key_end(x, 0)
_cats = list(CATS.items())
for i, chunk in ((1, _cats[:3]), (2, _cats[3:])):
    x = key_row(i, f"Steer hue ({N_STEERS})" if i == 1 else "")
    for c, (lab, col) in chunk:
        ax.add_patch(Rectangle((x, KY[i] - 0.6), 1.2, 1.2, fc=col, ec=col, lw=0.3))
        x = key_text(x + 1.8, KY[i], f"{lab} ({CAT_COUNT[c]})") + 2.6
    key_end(x, i)
x = key_row(3, "Steer marks")
ax.add_patch(Rectangle((x, KY[3] - 0.6), 1.2, 1.2, fc=fs.INK, ec=fs.INK, lw=0.3))
x = key_text(x + 1.8, KY[3], f"blocking ({N_BLOCK})") + 2.2
ax.add_patch(Rectangle((x + 0.18, KY[3] - 0.42), 0.84, 0.84, fc="white", ec=fs.INK, lw=0.8))
x = key_text(x + 1.8, KY[3], f"wording ({N_WORD})") + 2.2
ax.add_patch(Rectangle((x, KY[3] - 0.6), 1.2, 1.2, fc="#BBBBBB", ec="#BBBBBB", lw=0.3))
ax.add_patch(Circle((x + 0.6, KY[3]), 0.27, fc="black"))
x = key_text(x + 1.8, KY[3], f"waived by O.J.R. ({len(WAIVED)})") + 2.2
ax.add_patch(Rectangle((x, KY[3] - 0.6), 1.2, 1.2, fc="#BBBBBB", ec="#BBBBBB", lw=0.3))
ax.add_patch(Circle((x + 0.6, KY[3]), 0.27, fc="white", ec="black", lw=0.5))
x = key_text(x + 1.8, KY[3], f"part waived ({len(PART_WAIVED)})") + 5.0
x = key_text(x, KY[3], "Arms", fontweight="bold") + 1.6
ax.plot([x, x + 4.5], [KY[3]] * 2, color=ARM_C, lw=0.8)
x = key_text(x + 5.2, KY[3], "confirmatory") + 2.0
ax.plot([x, x + 4.5], [KY[3]] * 2, color=ARM_C, lw=0.8, ls=(0, (2.2, 1.3)))
x = key_text(x + 5.2, KY[3], "exploratory")
key_end(x, 3)
x = key_row(4, "Dead ends")
for kind, lab in (("red", "failed on data"), ("orange", "withdrawn or narrowed"), ("grey", "dropped"),
                  ("bug", "error fixed")):
    end_glyph(ax, x + 0.8, KY[4], kind)
    x = key_text(x + 2.1, KY[4], lab) + 2.0
x = key_text(x + 3.0, KY[4], "Tests", fontweight="bold") + 1.6
dot(ax, x + 0.5, KY[4], True)
x = key_text(x + 1.4, KY[4], "passed") + 1.6
dot(ax, x + 0.5, KY[4], False)
x = key_text(x + 1.4, KY[4], "failed")
key_end(x, 4)
# seal key sits at the right of the 'Steer hue' rows
x = 118.0
x = key_text(x, KY[1], "Freezes and seals", fontweight="bold") + 1.6
padlock(ax, x + 0.9, KY[1])
x = key_text(x + 2.3, KY[1], "SHA256 / commit") + 1.8
key_end(x, 1)
x = 118.0
ax.add_patch(Rectangle((x, KY[2] - 0.6), 2.4, 1.2, fc="white", ec="#9A9A9A", hatch="//////", lw=0.4))
x = key_text(x + 3.0, KY[2], "sealed") + 1.6
ax.add_patch(Rectangle((x, KY[2] - 0.6), 2.4, 1.2, fc=fs.INK, ec="none"))
ax.add_patch(Circle((x + 0.2, KY[2]), 0.62, fc="white", ec=fs.INK, lw=0.5, zorder=5))
x = key_text(x + 3.0, KY[2], "looked once, then spent") + 1.6
key_end(x, 2)

# --- lanes --------------------------------------------------------------------------------------------
for L in LANES:
    k = L["key"]
    g = lane_geo[k]
    rail = g["rail"]
    ps = [t[1:] for c in COLS for t in L["cols"][c] if t.startswith("P")]
    if ps:
        d0, d1 = PASSES[ps[0]]["date"], PASSES[ps[-1]]["date"]
        span = f"Passes {ps[0]}–{ps[-1]} · {d0[8:].lstrip('0')}–{d1[8:].lstrip('0')} Dec 2026" if d0 != d1 else \
            f"Passes {ps[0]}–{ps[-1]} · {d0[8:].lstrip('0')} Dec 2026"
    else:
        span = "commits f1484c3–b42b8cd · 13 Dec 2026"
    tx = key_text(1.4, g["title"] + 1.6, L["title"], size=FS_LANE, fontweight="bold")
    key_text(tx + 2.0, g["title"] + 1.6, span, size=FS_ARM, style="italic", color="#444444")
    # rail
    ax.plot([X0 - 0.5, SPINE_X], [rail, rail], color=fs.INK, lw=1.0, zorder=3, solid_capstyle="butt")
    ax.add_patch(Polygon([(SPINE_X, rail), (SPINE_X - 1.4, rail - 0.7), (SPINE_X - 1.4, rail + 0.7)], closed=True,
                         fc=fs.INK, ec="none", zorder=4))
    # arms
    for a in ARMS[k]:
        yl = g["arm_top"] + (lane_levels(k) - a["level"]) * LEVEL_H + 1.4
        xb = xref(k, a["b"])
        xe = SPINE_X - 0.3 if a["e"] == "spine" else xref(k, a["e"])
        ls = "-" if a["style"] == "solid" else (0, (2.2, 1.3))
        ax.plot([xb, xb, xb + 0.9, xe], [rail, yl + 0.9, yl, yl], color=ARM_C, lw=0.75, ls=ls, zorder=2,
                solid_joinstyle="round")
        if a["e"] == "spine":
            ax.plot([xe, SPINE_X], [yl, yl], color=ARM_C, lw=0.75, zorder=2)
        else:
            end_glyph(ax, xe + 0.9, yl, a.get("end", "red"))
        ax.text(xref(k, a["lx"]) if "lx" in a else xb + 1.3, yl - 0.6, a["label"], fontsize=FS_ARM, va="baseline", ha="left", color=fs.INK, zorder=4)
        a["_y"] = yl
    army = {a["id"]: a["_y"] for a in ARMS[k]}
    # twigs
    for (tok, dx, lev, sty, kind, cid) in TWIGS[k]:
        xe = TWIG_X[(k, cid)]
        yl = g["arm_top"] + (lane_levels(k) - lev) * LEVEL_H + 1.4
        ls = "-" if sty == "solid" else (0, (1.6, 1.0))
        ax.plot([xe - 1.0, xe], [rail, yl + 0.8], color=ARM_C, lw=0.75, ls=ls, zorder=2)
        end_glyph(ax, xe, yl, kind)
    for (arm, tok, dx, kind, cid) in ONARM[k]:
        end_glyph(ax, ONARM_X[(k, cid)], army[arm], kind, s=0.6)
    # ledgers
    for (tok, arm, name), xd in LEDGER_X[k].items():
        if name.endswith(":before"):
            continue
        ok = next(o for n, o in LEDGER[tok][arm] if n == name)
        dot(ax, xd, army[arm], ok)
        if (tok, arm, name) in BEFORE_AFTER:
            xb4 = LEDGER_X[k][(tok, arm, name + ":before")]
            dot(ax, xb4, army[arm], False)
            ax.annotate("", xy=(xd - 0.55, army[arm]), xytext=(xb4 + 0.45, army[arm]),
                        arrowprops=dict(arrowstyle="-|>,head_length=0.25,head_width=0.14", lw=0.5, color=BUG_C,
                                        shrinkA=0, shrinkB=0), zorder=10)
    # passes, waffles, locks, no-audit ring
    for c in COLS:
        for t in L["cols"][c]:
            xl, xc, xr = POS[k][t]
            if t.startswith("P"):
                draw_pass(ax, xc, rail, t[1:])
                draw_waffle(ax, xc, g["waf_top"], t[1:])
            elif t.startswith("L"):
                lk = LOCKS[t[1:]]
                padlock(ax, xc, rail, solid=lk["solid"])
                for j, s in enumerate(lk["lines"]):
                    xx = xc + (j - (len(lk["lines"]) - 1) / 2) * 1.75
                    ax.text(xx, rail + 1.7, s, fontsize=FS_TINY, rotation=90, ha="center", va="top",
                            family="DejaVu Sans Mono", color="#333333", zorder=8)
            elif t == "N":
                ax.add_patch(Circle((xc, rail), R_PASS, fc="white", ec="#8F8F8F", lw=0.8, ls=(0, (1.4, 0.9)),
                                    zorder=7))
    # comb (teeth hang from just below whatever already hangs under the rail at that x)
    for (xa, kind, text, row, side, xe, xt) in PLACED[k]:
        yr = rail + COMB_BASE + row * ROW_H
        yt = rail + floor_dy(OBS[k], xa, xa) + 0.75
        assert yt < yr - 0.6, f"comb tooth too short: {text}"
        ax.plot([xa, xa, xe], [yt, yr, yr], color="#A0A0A0", lw=0.4, zorder=2, solid_joinstyle="miter")
        end_glyph(ax, xa, yt, kind, s=0.62)
        ax.text(xe + (0.3 if side == "R" else -0.3), yr, text, fontsize=FS_COMB, va="center",
                ha="left" if side == "R" else "right", zorder=4)
    # seal lanes
    tiers = [("DEV", None), ("VAL_DEV", "val"), ("VAULT_FINAL", "vault")]
    looks = {"v1": {"val": ["Kv1val"], "vault": ["Kv1vault"]}, "t56": {"val": [], "vault": ["Kt56"]},
             "kt": {"val": ["Kktval"], "vault": ["Kktvault"]}, "cor": {"val": ["Kc21", "Kc24"], "vault": ["Kc25"]}}
    spent_from_start = {"t56": {"val", "vault"}, "kt": {"val", "vault"}}
    for j, (name, tier) in enumerate(tiers):
        yb = g["seal_top"] + j * 1.75
        ax.text(X0 - 1.3, yb + 0.62, name, fontsize=FS_TINY, ha="right", va="center", color="#333333")
        if tier is None:
            ax.add_patch(Rectangle((X0, yb), SPINE_X - X0, 1.25, fc="#E3E3E3", ec="none", zorder=2))
            continue
        lk = looks[k][tier]
        xs = [POS[k][t][1] for t in lk]
        if tier in spent_from_start.get(k, set()) or not xs:
            x_spent = X0
        else:
            x_spent = xs[0]
        if x_spent > X0:
            ax.add_patch(Rectangle((X0, yb), x_spent - X0, 1.25, fc="white", ec="#A0A0A0", lw=0.35,
                                   hatch="//////", zorder=2))
        ax.add_patch(Rectangle((x_spent, yb), SPINE_X - x_spent, 1.25, fc=fs.INK, ec="none", zorder=2))
        for xx in xs:
            ax.add_patch(Circle((xx, yb + 0.62), 0.66, fc="white", ec=fs.INK, lw=0.5, zorder=5))
        if k == "cor" and tier == "val":
            xa = POS[k]["Mabort"][1]
            ax.add_patch(Circle((xa, yb + 0.62), 0.5, fc="#9E9E9E", ec="white", lw=0.3, zorder=5))

# --- merge spine --------------------------------------------------------------------------------------
y_top = lane_geo["v1"]["rail"]
y_end = lane_geo["cor"]["bottom"] + 1.2
ax.plot([SPINE_X, SPINE_X], [y_top, y_end], color=fs.INK, lw=2.0, zorder=3, solid_capstyle="butt")
ax.plot([SPINE_X, SPINE_X - 4.0], [y_end, y_end], color=fs.INK, lw=1.2, zorder=3)
ax.add_patch(Polygon([(SPINE_X - 5.6, y_end), (SPINE_X - 3.8, y_end - 0.9), (SPINE_X - 3.8, y_end + 0.9)],
                     closed=True, fc=fs.INK, ec="none", zorder=4))
_t = ax.text(SPINE_X - 6.3, y_end, "All lanes merge into the Mode C manuscript, cleared at Pass 25", fontsize=FS_ARM, ha="right", va="center", style="italic")

# --- panel letters (anchor the legend paragraphs) -------------------------------------------------------
fs_letter = dict(fontsize=fs.PANEL, fontweight="bold", va="center", ha="left", zorder=12)
ax.text(1.2, 3.9, "a", **fs_letter)
ax.text(X0 - 5.6, lane_geo["v1"]["rail"] + 3.4, "b", **fs_letter)
ax.text(X0 - 5.6, lane_geo["v1"]["arm_top"] + 2.0, "c", **fs_letter)
ax.text(X0 - 5.6, lane_geo["v1"]["rail"], "d", **fs_letter)
ax.text(1.2, lane_geo["v1"]["seal_top"] - 1.4, "e", **fs_letter)

# --- legend ---------------------------------------------------------------------------------------------
fs.legend_block(fig, LEG_TITLE, LEG, top_in=LEG_H_IN - 0.02)

# --- overlap audit: no two visible texts may intersect ----------------------------------------------------
fig.canvas.draw()
_r = fig.canvas.get_renderer()
_txts = [t for t in ax.texts if t.get_visible() and t.get_text().strip()]
_bbs = [t.get_window_extent(_r) for t in _txts]
_bad = []
for i in range(len(_txts)):
    for j in range(i + 1, len(_txts)):
        a, b = _bbs[i], _bbs[j]
        if a.x0 < b.x1 - 1 and b.x0 < a.x1 - 1 and a.y0 < b.y1 - 1 and b.y0 < a.y1 - 1:
            _bad.append((_txts[i].get_text()[:40], _txts[j].get_text()[:40]))
assert not _bad, f"overlapping on-canvas text: {_bad}"
_axbb = ax.get_window_extent(_r)
for t, bb in zip(_txts, _bbs):
    assert bb.x0 >= _axbb.x0 - 1 and bb.x1 <= _axbb.x1 + 1, f"text leaves the drawing area: {t.get_text()[:40]}"

print(f"passes: {N_PASS_ENTRIES} log entries = {N_PASS_NUMBERS} numbered passes + 20b, 20c; verdicts {dict(VCOUNT)}")
print(f"steers: {N_STEERS} ({N_BLOCK} blocking, {N_WORD} wording); waived {WAIVED}; part-waived {PART_WAIVED}")
print(f"categories: {dict(CAT_COUNT)}")
print(f"SHA256 padlock lines: {N_SHA_LOCKS}; canvas {fs.FIG_W / fs.MM:.0f} x {H_IN / fs.MM:.1f} mm")
fs.save(fig, "process_governance")
