"""Repository process diagram — research and audit governance cycle of WEFT-Phase. Repository documentation
only: never embedded in the manuscript PDF and never cited in its prose.

Every audit pass, every numbered steer, its tag and its pass are PARSED from docs/audit/AUDIT_LOG.md and
cross-checked (assert) against the steer ledger in AUDIT_STATE.md. Test-dot ledgers are parsed from the
committed confirmatory JSONs. Commit hashes and dates come from git; the pre-unseal lock hash is recomputed.
The only hand-made input is the steer *category* (our grouping, listed in STEER_KIND below) and the short
labels for withdrawn claims, each of which is asserted to appear verbatim in the audit log or state files.

Writes figures/process_governance.{png,pdf}.
"""
from __future__ import annotations

import hashlib
import re
import subprocess

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

import figstyle_phase as S

S.setup()
REPO = S.REPO
LOG = (REPO / "docs/audit/AUDIT_LOG.md").read_text()
STATE = (REPO / "AUDIT_STATE.md").read_text()
NOTEBOOK = (REPO / "LAB_NOTEBOOK.md").read_text()
KILL = (REPO / "KILL_REPORT.md").read_text()
CORPUS = LOG + STATE + NOTEBOOK + KILL

# ============================================================== parse audit passes
pass_hdr = list(re.finditer(r"^## Pass (\d+) — (.+)$", LOG, flags=re.M))
passes = {}
for i, m in enumerate(pass_hdr):
    n = int(m.group(1))
    body = LOG[m.end(): pass_hdr[i + 1].start() if i + 1 < len(pass_hdr) else len(LOG)]
    date = re.search(r"\((2026-\d\d-\d\d)\)\s*$", m.group(2))
    assert date, m.group(0)
    passes[n] = dict(title=m.group(2), body=body, date=date.group(1))
assert sorted(passes) == list(range(1, 16)), sorted(passes)

# verdict class per pass, each asserted against a phrase in that pass's own verdict text
VERDICT = {
    1: ("NO-GO", "Scope NOT signed off"), 2: ("NO-GO", "is not signed off yet"), 3: ("GO", "The auditor signs off `Pre-CP0`"),
    4: ("NO-GO", "is **not signed off**"), 5: ("GO", "**The auditor signs off `CP0`.**"),
    6: ("COND", "the **KILL on `G1.B(iii)` is confirmed**"), 7: ("NO-GO", "Not cleared to open `VAL_DEV`"),
    8: ("COND", "once a document-only amendment"), 9: ("COND", "is NOT cleared"),
    10: ("NO-GO", "**`AUDIT 3` (`VAULT_FINAL` unseal) is NOT cleared.**"),
    11: ("NO-GO", "**`AUDIT 3` (`VAULT_FINAL` unseal) is NOT cleared.**"),
    12: ("GO", "is CLEARED from the auditor's side"), 13: ("GO", "`AUDIT 3` is **accepted**"),
    14: ("GO", "Steers 26, 30 and 42 are **verified closed**"),
    15: ("NO-GO", "**The manuscript is not cleared as written.**"),
}
for n, (_, phrase) in VERDICT.items():
    assert phrase in passes[n]["body"], (n, phrase)

# ============================================================== parse steers (first tagged occurrence = definition)
steers = {}
for n, p in passes.items():
    for m in re.finditer(r"\*\*Steer (\d+) `\[(BLOCKING|WORDING)\]`([^\n]*)", p["body"]):
        k = int(m.group(1))
        if k in steers:
            continue
        rest = m.group(3)
        if re.match(r"\s*—\s*`?(VERIFIED_CLOSED|NOT|still)", rest) or "VERIFIED_CLOSED" in rest[:40]:
            continue  # a verification line, not a definition
        steers[k] = dict(pass_=n, tag=m.group(2), waived="→ `[WAIVED — O.J.R.]`" in rest,
                         partly=("part `[WAIVED — O.J.R.]`" in rest), line=rest)
assert sorted(steers) == list(range(1, 50)), sorted(set(range(1, 50)) ^ set(steers))
assert [k for k, s in steers.items() if s["waived"]] == [8]
assert [k for k, s in steers.items() if s["partly"]] == [6]

# cross-check the defining pass against the AUDIT_STATE.md ledger
for row in re.finditer(r"^\|\s*([\d–, ]+)\s*\|\s*(\d+)\s*\|", STATE, flags=re.M):
    ids = []
    for part in row.group(1).split(","):
        part = part.strip()
        if "–" in part:
            a, b = part.split("–")
            ids += list(range(int(a), int(b) + 1))
        elif part:
            ids.append(int(part))
    for k in ids:
        assert steers[k]["pass_"] == int(row.group(2)), (k, steers[k]["pass_"], row.group(2))
n_block = sum(s["tag"] == "BLOCKING" for s in steers.values())
n_word = sum(s["tag"] == "WORDING" for s in steers.values())

# steer kind: our own grouping (the only hand-made classification in this figure)
KINDS = {
    "held": ("held-out data & prespecification", "#0072B2"),
    "stat": ("statistical inference", "#56B4E9"),
    "ctrl": ("controls & nulls", "#009E73"),
    "prov": ("provenance & safeguards", "#E69F00"),
    "claim": ("claims beyond the evidence", "#CC79A7"),
    "word": ("wording & records", "#999999"),
}
STEER_KIND = {1: "held", 2: "ctrl", 3: "stat", 4: "stat", 5: "held", 6: "held", 7: "stat", 8: "held", 9: "claim",
              10: "word", 11: "held", 12: "held", 13: "word", 14: "claim", 15: "ctrl", 16: "ctrl", 17: "word",
              18: "claim", 19: "prov", 20: "word", 21: "ctrl", 22: "ctrl", 23: "stat", 24: "claim", 25: "claim",
              26: "claim", 27: "claim", 28: "held", 29: "word", 30: "word", 31: "prov", 32: "held", 33: "word",
              34: "stat", 35: "prov", 36: "prov", 37: "prov", 38: "held", 39: "prov", 40: "word", 41: "word",
              42: "claim", 43: "prov", 44: "stat", 45: "held", 46: "ctrl", 47: "claim", 48: "word", 49: "claim"}
assert sorted(STEER_KIND) == sorted(steers)

# ============================================================== commits, dates, lock hash, splits


def git_date(sha: str) -> str:
    return subprocess.run(["git", "-C", str(REPO), "show", "-s", "--format=%cs", sha], capture_output=True,
                          text=True, check=True).stdout.strip()


COMMITS = {"freeze": "0cce49b", "prereg": "f718b07", "valrun": "766b81a", "lockc": "48caec5", "vault": "eb6ae29",
           "pkg": "c2cb1d2", "s26": "cceac8a", "m1": "6cd8fef", "kill": "8d9d39f",
           "t56pre": "9ed0811", "t56run": "847779e", "posthoc": "ecc346b"}
CDATE = {k: git_date(v) for k, v in COMMITS.items()}
lock = S.load("splits/AUDIT3_LOCK.json")
lock_sha = hashlib.sha256((REPO / "splits/AUDIT3_LOCK.json").read_bytes()).hexdigest()
assert lock_sha.startswith("eab2d7cc") and lock["code_commit"].startswith(COMMITS["lockc"])
assert lock["frozen_dev_commit"].startswith(COMMITS["freeze"])
n_lock = sum(len(lock[k]) for k in ("script_sha256s", "bigwig_sha256s", "input_sha256s", "mask_decompressed_sha256s",
                                    "reference_json_sha256s"))
assert n_lock == 58
sp = [ln.split("\t") for ln in (REPO / "splits/human_chrom_splits.tsv").read_text().strip().split("\n")[1:]]
tot = sum(int(r[3]) for r in sp)
frac = {t: 100 * sum(int(r[3]) for r in sp if r[4] == t) / tot for t in ("DEV", "VAL_DEV", "VAULT_FINAL")}
nchr = {t: sum(r[4] == t for r in sp) for t in frac}
assert abs(frac["DEV"] - 51.15) < 0.01 and abs(frac["VAL_DEV"] - 25.34) < 0.01 and abs(frac["VAULT_FINAL"] - 23.51) < 0.01

# ============================================================== confirmatory ledgers
cp1 = S.load("cp1_g1b_claimB.json")
assert cp1["G1B_numeric_gating_passed_pending_OJR_S1_plots"] is False
a2 = S.load("audit2_valdev_summary.json")
a3 = S.load("audit3_vault_summary.json")
v04 = S.load("sandbox_v04_pioneer_tfs.json")
assert a2["tier1_pass_count"] == "10/12" and a2["tier2_pass_count"] == "3/9"


def a2_pass(r):
    v = r.get("PASS_ALL_5")
    return bool(v if v is not None else r.get("PASS_PRE_REG_RULE", r.get("PASS_A1_ONLY_RULE", r.get("PASS"))))


TRK = {1: [], 2: [], 3: [], 4: []}  # validation-holdout dots per track
for r in a2["tier1_arms"] + a2["tier2_arms"]:
    TRK[r["track"]].append((r["arm"], a2_pass(r)))
for k, r in a2["falsification_F2_track3_tfs"].items():
    TRK[3].append((k, bool(r["replicates_F2_joint_gate_same_phase"])))
assert sum(ok for _, ok in TRK[3]) == 0 and len(TRK[3]) == 5
VLT = {1: [], 2: [], 4: []}
for r in a3["physical_a2_arms"]:
    VLT[r["track"]].append((r["arm"], r["PASS_ALL_5"]))
VLT[2].append(("SHL35", a3["shl35_docking_passed"]))
VLT[4].append(("1000G", a3["germline_a1_only_passed"]))
for r in a3["ojr_extension_cfdna_donors"]:
    VLT[4].append((r["arm"], r["PASS_ALL_5"]))
assert all(ok for v in VLT.values() for _, ok in v) and sum(len(v) for v in VLT.values()) == 15
retired_val = [a for t in (1, 2, 4) for a, ok in TRK[t] if not ok]
s26 = v04["summary_steer26"]

# withdrawn / narrowed claims and other closures: each label's evidence token must occur in the committed record
COMB = [  # (x, colour code, label, evidence substring)
    (21.0, "fail", "Claim B killed (single window)", "KILLED"),
    (22.6, "note", "TA-AT channel not met (signed off)", "`G1.0` failed as registered"),
    (46.2, "wd", "'240×' PFV ratio", "240×"),
    (47.8, "wd", "'9/9 at p = 0.001'", "9/9 at p=0.001"),
    (49.4, "wd", "'6-4PP cell/naked 23.2'", "23.2"),
    (51.0, "wd", "'opposite-phase germline'", "opposite-phase germline"),
    (52.6, "wd", "'8/8 strengthen'", "8/8 strengthen"),
    (54.2, "wd", "pioneer eviction; TF boundary", "negative boundary"),
    (57.4, "fail", "HIV-1 (293T) retired", "HIV1_293T_WT"),
    (59.0, "fail", "cfDNA midpoints retired", "cfDNA_Mono_160_175_Midpoint"),
    (60.6, "fail", f"{sum(1 for a in retired_val if a.startswith('SBS'))} secondary somatic arms retired", "SBS4_Liver"),
    (62.2, "fail", "TF sites 0/5, retired", "0/5"),
    (63.8, "note", "naked (6-4) recurs: 'consistent with'", "consistent with"),
    (65.4, "dis", "uncommitted scripts (disclosed)", "uncommitted"),
    (68.6, "dis", "aborted pre-check (disclosed)", "aborted"),
    (84.0, "dis", "doc edit during run (disclosed)", "AGENTS.md"),
    (85.6, "dis", "EC2 reclaimed after archive", "S3_EC2_ARCHIVE_COMPLETE"),
    (93.9, "note", "Steers 26, 30, 42 closed (Pass 14)", "Steers 26, 30 and 42: `VERIFIED_CLOSED`"),
    (95.6, "dis", "uncommitted Track 5–6 scripts", "Runner scripts committed before running"),
    (97.2, "note", "Steers 43–49 closed, Pass 16 waived", "CLOSED (Pass 16 waived — O.J.R.)"),
    (98.8, "note", "post-hoc depth check, unaudited", "CLOSED (Pass 16 waived — O.J.R.)"),
]
# the post-hoc check is recorded by its own commit, which adds the committed result file
assert "equal_depth_6mer" in S.load("track5_posthoc_equal_depth.json")["drosophila_dm6"]
for _, _, lbl, tok in COMB:
    assert tok in CORPUS, (lbl, tok)

# ============================================================== layout
LEG_TITLE = "Repository Process Diagram | Research, audit and split timeline."
LEG = [
    "Repository documentation only, not part of the paper. Read left to right through the shaded "
    "stage columns, whose repository names are kept so the logs can be traced. Methods were developed by an AI "
    "implementer (Gemini Neon) under the direction of the human investigator; every audit was by a separate model "
    "family (Claude Fable 5.2) that read code and results but never edited them.",
    "a) Arms, tests and dead ends. Lines above the spine are the investigation arms (solid = carried to "
    "confirmation, dashed = exploratory or retired). Dots on each arm at a sealed look are its prespecified tests "
    "(filled = passed, open red = failed); every test-set test passed and there was no post-unblinding code "
    "change.",
    "b) Stages, audits and steers. The spine runs from scope review and checkpoints (CP0, CP1) before any biology, "
    f"through open exploration on the development set (DEV, {nchr['DEV']} human chromosomes, {frac['DEV']:.2f}% of "
    "autosomal sequence), an external read-only audit (AUDIT 1) that had to say GO before the validation set "
    f"could be opened, a single look at the validation set (VAL_DEV, {nchr['VAL_DEV']} chromosomes, "
    f"{frac['VAL_DEV']:.2f}%), hardening of the run safeguards and a single look at the final test set "
    f"(VAULT_FINAL, {nchr['VAULT_FINAL']} chromosomes, {frac['VAULT_FINAL']:.2f}%), to packaging and manuscript. "
    f"Circles are the {len(passes)} audit passes (vermilion = NO-GO, black = GO, ringed = conditional GO); the "
    f"small squares under each are the auditor's numbered requests ('steers', {len(steers)} in total: {n_block} "
    f"BLOCKING, filled, meaning work could not proceed until fixed; {n_word} WORDING, outlined, a change to how a "
    "result may be described). Square colour = kind of problem raised (our own grouping); a black dot marks the one "
    "steer waived in full by the investigator (Steer 8), a small ring the one waived in part (Steer 6). Padlocks "
    f"mark SHA256 freezes made before a sealed look, including the {n_lock}-hash pre-unseal lock "
    f"({lock_sha[:8]}…). "
    f"The last padlock is the cross-phylum and plasma DNA work (Tracks 5 and 6), frozen at {COMMITS['t56pre']} and run at "
    f"{COMMITS['t56run']}; Pass 15 accepted its numbers but asked for seven changes (Steers 43–49), since "
    "made; the investigator closed them and waived a Pass 16. A later post-hoc check of read depth and replicate pairing ("
    f"{COMMITS['posthoc']}) kept every in vivo-minus-naked signal; it has not been audited. The three dots are the fly (3 of 3 testable criteria), worm and plasma results. Track 6 read new donors on three final-test chromosomes, as it had prespecified.",
    "c) What was closed at each point: red × = failed on data, orange × = claim withdrawn or narrowed after audit, "
    "grey ring = a deviation or a check that changed wording, ! = a provenance gap disclosed in the record.",
    "d) Data tiers: open (DEV), sealed (hatched), looked at once (white dot) and spent (black).",
]
leg_h = S.legend_height(LEG_TITLE, LEG)
PANEL_H = 4.37
H = PANEL_H + leg_h + 0.10
fig = plt.figure(figsize=(S.FIG_W, H), dpi=300)
ax = fig.add_axes([0.01, (H - PANEL_H + 0.02) / H, 0.98, (PANEL_H - 0.06) / H])
XW, YH = 100.0, 100.0 * (PANEL_H - 0.06) / (0.98 * S.FIG_W)
ax.set_xlim(0, XW)
ax.set_ylim(0, YH)
ax.axis("off")
SPINE = 34.0

COLS = [  # (x0, x1, title, subtitle)
    (0.0, 12.5, "SCOPE", "Pre-CP0 review"),
    (12.5, 25.5, "CP0 / CP1", "splits, oracles, smoke test"),
    (25.5, 44.5, "SANDBOX", "open climbing on DEV"),
    (44.5, 56.5, "AUDIT 1", "GO needed for VAL_DEV"),
    (56.5, 66.0, "VAL_DEV", "a single look"),
    (66.0, 77.0, "HARDENING", "safeguards"),
    (77.0, 84.6, "VAULT_FINAL", "one look"),
    (84.6, 100.0, "RELEASE", "package, manuscript"),
]
for i, (x0, x1, t, st) in enumerate(COLS):
    if i % 2 == 0:
        ax.add_patch(Rectangle((x0, 0.0), x1 - x0, YH - 1.0, fc="#F4F4F4", ec="none", zorder=0))
    ax.text((x0 + x1) / 2, YH - 1.6, t, ha="center", va="top", fontsize=S.SMALL, fontweight="bold")
    ax.text((x0 + x1) / 2, YH - 3.4, st, ha="center", va="top", fontsize=S.SMALL - 1.4, color="#555555")

VCOL = {"NO-GO": S.OUT, "GO": S.INK, "COND": S.OUT}


def node_box(x, lbl, sub=None, dark=False, w=5.6, accent=None):
    ax.add_patch(FancyBboxPatch((x - w / 2, SPINE - 1.7), w, 3.4, boxstyle="round,pad=0.0,rounding_size=0.5",
                                fc=S.INK if dark else ("#FFF4E0" if accent else "white"),
                                ec=S.INK if not accent else accent, lw=0.7, zorder=3))
    ax.text(x, SPINE + (0.5 if sub else 0), lbl, ha="center", va="center", fontsize=S.SMALL - 1.6,
            color="white" if dark else S.INK, fontweight="bold", zorder=4)
    if sub:
        ax.text(x, SPINE - 0.85, sub, ha="center", va="center", fontsize=S.SMALL - 2.4,
                color="#DDDDDD" if dark else "#555555", zorder=4)


def padlock(x, y, lbl=None):
    ax.add_patch(Rectangle((x - 0.55, y - 0.45), 1.1, 0.9, fc=S.AMBER, ec="none", zorder=5))
    th = np.linspace(0, np.pi, 30)
    ax.plot(x + 0.38 * np.cos(th), y + 0.45 + 0.5 * np.sin(th), color=S.AMBER, lw=1.0, zorder=5)
    if lbl:
        ax.text(x, y + 1.15, lbl, ha="center", va="bottom", fontsize=S.SMALL - 2.4, color="#8A5A00", linespacing=0.95)


def audit_circle(x, n):
    v = VERDICT[n][0]
    r = 1.35
    if v == "COND":
        ax.add_patch(Circle((x, SPINE), r, fc=S.INK, ec=S.OUT, lw=1.6, zorder=4))
    else:
        ax.add_patch(Circle((x, SPINE), r, fc=VCOL[v], ec="white", lw=0.6, zorder=4))
    ax.text(x, SPINE, str(n), ha="center", va="center", fontsize=S.SMALL - 0.8, color="white", fontweight="bold",
            zorder=5)
    mine = sorted(k for k, s in steers.items() if s["pass_"] == n)
    sq, gap = 0.85, 0.22
    ncol = 3
    for j, k in enumerate(mine):
        rr, cc = divmod(j, ncol)
        x0 = x - (ncol * sq + (ncol - 1) * gap) / 2 + cc * (sq + gap)
        y0 = SPINE - 2.2 - rr * (sq + gap) - sq
        col = KINDS[STEER_KIND[k]][1]
        blk = steers[k]["tag"] == "BLOCKING"
        ax.add_patch(Rectangle((x0, y0), sq, sq, fc=col if blk else "white", ec=col, lw=0.7, zorder=4))
        if steers[k]["waived"]:
            ax.add_patch(Circle((x0 + sq / 2, y0 + sq / 2), 0.2, fc=S.INK, ec="none", zorder=5))
        if steers[k]["partly"]:
            ax.add_patch(Circle((x0 + sq / 2, y0 + sq / 2), 0.2, fc="white", ec=S.INK, lw=0.5, zorder=5))
    if not mine:
        ax.text(x, SPINE - 2.4, "none", ha="center", va="top", fontsize=S.SMALL - 2.2, color="#777777")
    ax.text(x, SPINE + 1.75, passes[n]["date"][5:].replace("-", "/"), ha="center", va="bottom",
            fontsize=S.SMALL - 2.4, color="#777777")


# spine
ax.annotate("", xy=(99.5, SPINE), xytext=(0.6, SPINE), arrowprops=dict(arrowstyle="-|>", color=S.INK, lw=1.4,
                                                                       mutation_scale=7), zorder=1)
PX = {1: 3.4, 2: 6.8, 3: 10.2, 4: 15.6, 5: 18.5, 6: 24.6, 7: 46.4, 8: 51.4, 9: 62.9, 10: 68.0, 11: 71.0, 12: 75.4,
      13: 82.9, 14: 93.9, 15: 98.4}
node_box(1.6, "scope", w=2.6) if False else None
padlock(13.0, SPINE + 2.6, "splits\nlocked")
node_box(21.55, "CP1", "smoke", w=3.0)
for xx, lbl, sub in ((28.0, "v0.1", "cancer"), (31.5, "v0.2", "theory"), (35.0, "v0.3", "integr."),
                     (38.5, "v0.4–5", "TF, dmg."), (42.0, "v0.6–7", "nulls")):
    node_box(xx, lbl, sub, w=3.3, accent=S.AMBER)
padlock(48.9, SPINE + 2.6, COMMITS["freeze"])
padlock(54.2, SPINE + 2.6, COMMITS["prereg"])
node_box(58.9, "VAL_DEV", f"{a2['tier1_pass_count']} · {a2['tier2_pass_count']}", dark=True, w=4.4)
padlock(73.2, SPINE + 2.6, f"{lock_sha[:8]}\n{n_lock} hashes")
node_box(79.4, "VAULT", "all pass", dark=True, w=4.0)
node_box(86.75, "pkg.", COMMITS["pkg"], w=3.9)
assert max(passes) == 15 and COMMITS["t56run"] in passes[15]["body"], "new audit pass: redraw the RELEASE column"
assert passes[14]["date"] <= CDATE["t56run"] <= passes[15]["date"]
t5v = S.load("track5_cross_phylum_uv.json")["verdicts"]
t6u = S.load("track6_unique_donors_summary.json")["unique_individuals_summary"]["combined_278"]["rank12"]
T56 = [("fly", all(v for k, v in t5v["drosophila_primary_6mer"].items() if isinstance(v, bool))),
       ("worm", all(t5v["celegans_primary_outside_PATC_275_6mer"].values())),
       ("plasma", t6u["frac_signed_0deg_gt_0"] == t6u["phase_distribution"]["frac_within_30deg_of_0"] == 1.0)]
assert len(re.findall(r"^\| 4[3-9] \| 15 \|.*CLOSED \(Pass 16 waived — O\.J\.R\.\)", STATE, flags=re.M)) == 7, "steer status moved: update text"
padlock(96.15, SPINE + 2.6, f"T5–6\n{COMMITS['t56pre']}")
# manuscript stages ticked in the committed checklist (parsed, not typed)
import re as _re
_ck = (REPO / "manuscript/MANUSCRIPT_CHECKLIST.md").read_text()
_stages = _re.findall(r"^- \[([ x])\] \*\*(M[0-9.]+) ", _ck, flags=_re.M)
assert [m for _, m in _stages] == ["M1", "M2", "M3", "M4", "M5", "M6", "M6.5", "M7"], _stages
_done = [m for x, m in _stages if x == "x"]
assert _done == [m for _, m in _stages][:len(_done)], "checklist ticks must be contiguous"
node_box(90.5, "paper", f"M1–{_done[-1]}" if len(_done) > 1 else _done[0], w=3.7,
         accent=S.GREEN)
for n, x in PX.items():
    audit_circle(x, n)

# arms above the spine
ARM_Y = {"claimA": SPINE + 15.6, "claimB": SPINE + 17.8, 1: SPINE + 7.6, 2: SPINE + 10.4, 4: SPINE + 13.0,
         3: SPINE + 5.0}


def arm(y, x0, x1, col, ls="-", lw=1.1, branch=None):
    if branch is not None:
        t = np.linspace(0, 1, 30)
        ax.plot(branch + (x0 - branch) * t, SPINE + 1.7 + (y - SPINE - 1.7) * (1 - (1 - t) ** 2), color=col, lw=lw,
                ls=ls, zorder=2)
    ax.plot([x0, x1], [y, y], color=col, lw=lw, ls=ls, zorder=2)


def x_mark(x, y, col):
    ax.plot([x], [y], marker="x", ms=4.5, mew=1.4, color=col, zorder=6)


def ledger(x, y, items, per=6):
    for j, (_, ok) in enumerate(items):
        rr, cc = divmod(j, per)
        xx, yy = x + cc * 0.85, y + 0.75 + rr * 0.8
        ax.plot([xx], [yy], "o", ms=2.6, mfc=S.INK if ok else "white", mec=S.INK if ok else S.FAIL, mew=0.7,
                zorder=6)


arm(ARM_Y["claimA"], 23.0, 27.0, S.INK, branch=21.6)
ax.text(23.0, ARM_Y["claimA"] + 0.5, "Claim A: dyad-centred oscillation (pooled) → becomes the method",
        fontsize=S.SMALL - 1.8, va="bottom")
arm(ARM_Y["claimB"], 23.0, 26.0, "#999999", ls=(0, (3, 2)), branch=21.0)
x_mark(26.0, ARM_Y["claimB"], S.FAIL)
ax.text(26.8, ARM_Y["claimB"], "Claim B: single-window phase-invariant detector → killed at CP1",
        fontsize=S.SMALL - 1.8, va="center", color=S.FAIL)
ledger(23.6, ARM_Y["claimA"] - 0.75, [("A", True)])
ledger(25.2, ARM_Y["claimB"] - 0.75, [("B", False)])
ax.plot([27.0, 28.4], [ARM_Y["claimA"], SPINE + 1.8], color=S.INK, lw=1.1, zorder=2)
TR_LBL = {1: "Track 1 · cancer signatures", 2: "Track 2 · integration",
          4: "Track 4 · damage, plasma DNA, germline", 3: "Track 3 · TF sites"}
TR_BR = {1: 28.4, 2: 35.2, 3: 38.6, 4: 38.6}
for t in (1, 2, 4):
    arm(ARM_Y[t], TR_BR[t] + 2.4, 98.0, S.INK, branch=TR_BR[t])
    ax.text(83.8, ARM_Y[t] + 0.3, TR_LBL[t], fontsize=S.SMALL - 2.2, va="bottom")
    ledger(57.3, ARM_Y[t], TRK[t], per=7)
    ledger(78.0, ARM_Y[t], VLT[t], per=7)
arm(ARM_Y[3], TR_BR[3] + 2.4, 63.6, "#999999", ls=(0, (3, 2)), branch=TR_BR[3])
ax.text(TR_BR[3] + 2.6, ARM_Y[3] + 0.3, TR_LBL[3] + f" ({s26['n_a2_hits']}/20 on DEV)", fontsize=S.SMALL - 2.2,
        va="bottom", color="#666666")
ledger(57.3, ARM_Y[3], TRK[3], per=7)
x_mark(64.0, ARM_Y[3], S.FAIL)
ax.text(64.8, ARM_Y[3], "retired", fontsize=S.SMALL - 2.0, va="center", color=S.FAIL)
ax.text(84.9, SPINE + 5.6, "Tracks 5–6", fontsize=S.SMALL - 2.2, va="center")
for j, (_, ok) in enumerate(T56):
    ax.plot([90.4 + 0.85 * j], [SPINE + 5.6], "o", ms=2.6, mfc=S.INK if ok else "white", mec=S.INK if ok else S.FAIL,
            mew=0.7, zorder=6)
ax.text(57.3, ARM_Y["claimB"] - 0.4, "prespecified tests", fontsize=S.SMALL - 1.8, ha="left", color="#555555")
ax.text(78.0, ARM_Y["claimB"] - 0.4, "four separate tallies", fontsize=S.SMALL - 1.8, ha="left", color="#555555")
ax.text(78.0, ARM_Y["claimB"] - 2.0, f"{a3['tier1_pass_count']} · {a3['tier2_a2_pass_count']} + docking · 1/1 · "
        f"{a3['ojr_extension_cfdna_extra_pass_count']}", fontsize=S.SMALL - 2.0, ha="left", color="#555555")

# comb
CY = SPINE - 12.5
ax.plot([1, 98], [CY, CY], color="#CCCCCC", lw=0.6, zorder=1)
CC = {"fail": S.FAIL, "wd": S.AMBER, "note": "#888888", "dis": S.INK}
for x, kind, lbl, _ in COMB:
    if kind in ("fail", "wd"):
        ax.plot([x], [CY], marker="x", ms=4.0, mew=1.3, color=CC[kind], zorder=3)
    elif kind == "note":
        ax.plot([x], [CY], "o", ms=3.6, mfc="white", mec=CC[kind], mew=0.9, zorder=3)
    else:
        ax.text(x, CY, "!", ha="center", va="center", fontsize=S.SMALL, fontweight="bold", color=CC[kind], zorder=3)
    ax.text(x, CY - 1.2, lbl, rotation=90, ha="center", va="top", fontsize=S.SMALL - 2.0,
            color=CC[kind] if kind != "note" else "#555555", linespacing=0.95)

# seal lanes
LY = 4.2
for i, (tier, x_look, lbl) in enumerate((("DEV", None, f"DEV · open throughout"),
                                          ("VAL_DEV", 58.9, "VAL_DEV · sealed"),
                                          ("VAULT_FINAL", 79.4, "VAULT_FINAL · sealed"))):
    y = LY - i * 1.5
    if x_look is None:
        ax.add_patch(Rectangle((1, y - 0.5), 97, 1.0, fc="#E2E2E2", ec="none"))
    else:
        ax.add_patch(Rectangle((1, y - 0.5), x_look - 1, 1.0, fc="white", ec="#AAAAAA", hatch="//////", lw=0.4))
        ax.add_patch(Rectangle((x_look, y - 0.5), 98 - x_look, 1.0, fc=S.INK, ec="none"))
        ax.add_patch(Circle((x_look, y), 0.62, fc="white", ec=S.INK, lw=0.6, zorder=4))
        ax.text(x_look + 1.2, y, "looked at once, then spent", fontsize=S.SMALL - 2.2, color="white", va="center")
    ax.text(1.5, y, lbl, fontsize=S.SMALL - 2.2, va="center", color="#333333",
            bbox=dict(fc="white", ec="none", pad=0.3) if x_look else None)

# key strip
KY = YH - 6.8
xk = 1.0
_rend = fig.canvas.get_renderer()


def x_end(t):
    bb = t.get_window_extent(renderer=_rend)
    return ax.transData.inverted().transform((bb.x1, bb.y0))[0]


xk = x_end(ax.text(xk, KY, "steer kind:", fontsize=S.SMALL - 1.6, va="center", fontweight="bold")) + 1.0
for key, (lbl, col) in KINDS.items():
    ax.add_patch(Rectangle((xk, KY - 0.4), 0.8, 0.8, fc=col, ec=col))
    t_ = ax.text(xk + 1.1, KY, lbl, fontsize=S.SMALL - 1.8, va="center")
    xk = x_end(t_) + 1.6
KY2 = KY - 2.1
items = [("sq_f", "BLOCKING"), ("sq_o", "WORDING"), ("dot", "waived (Steer 8)"), ("ring", "partly waived (6)"),
         ("c_no", "NO-GO"), ("c_go", "GO"), ("c_co", "conditional GO"), ("lock", "SHA256 freeze")]
xk = 1.0
for kind, lbl in items:
    if kind == "sq_f":
        ax.add_patch(Rectangle((xk, KY2 - 0.4), 0.8, 0.8, fc="#666666"))
    elif kind == "sq_o":
        ax.add_patch(Rectangle((xk, KY2 - 0.4), 0.8, 0.8, fc="white", ec="#666666", lw=0.7))
    elif kind in ("dot", "ring"):
        ax.add_patch(Rectangle((xk, KY2 - 0.4), 0.8, 0.8, fc="#0072B2"))
        ax.add_patch(Circle((xk + 0.4, KY2), 0.2, fc=S.INK if kind == "dot" else "white", ec=S.INK, lw=0.5))
    elif kind == "c_no":
        ax.add_patch(Circle((xk + 0.4, KY2), 0.55, fc=S.OUT))
    elif kind == "c_go":
        ax.add_patch(Circle((xk + 0.4, KY2), 0.55, fc=S.INK))
    elif kind == "c_co":
        ax.add_patch(Circle((xk + 0.4, KY2), 0.55, fc=S.INK, ec=S.OUT, lw=1.2))
    elif kind == "lock":
        padlock(xk + 0.4, KY2 - 0.2)
    t_ = ax.text(xk + 1.2, KY2, lbl, fontsize=S.SMALL - 1.8, va="center")
    xk = x_end(t_) + 1.6
ax.text(99.5, KY2, f"{len(passes)} passes · {len(steers)} steers ({n_block} blocking, {n_word} wording) · "
        "1 waived, 1 partly waived", fontsize=S.SMALL - 1.6, ha="right", va="center", fontweight="bold")

for let, yl in (("a", SPINE + 13.0), ("b", SPINE + 4.6), ("c", CY + 1.0), ("d", LY + 1.9)):
    ax.text(0.35, yl, let, fontsize=S.PANEL, fontweight="bold", ha="left", va="center", zorder=6)
S.legend_block(fig, LEG_TITLE, LEG, top_in=H - PANEL_H - 0.02)
print(f"parsed: {len(passes)} passes, {len(steers)} steers, {n_block} BLOCKING, {n_word} WORDING")
S.save(fig, "process_governance")
