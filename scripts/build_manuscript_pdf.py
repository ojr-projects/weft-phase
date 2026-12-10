#!/usr/bin/env python3
"""Build the single publication PDF (Mode C M6.5): manuscript/draft.md + figures -> manuscript/weft_phase_manuscript.pdf.

Deterministic. Converts the Markdown manuscript to LaTeX (XeTeX) and compiles it with Tectonic.

Requirements
  * Python >= 3.10 with ``markdown-it-py`` (CommonMark + GFM tables).
  * Tectonic >= 0.15 (``tectonic`` on PATH, or ``~/.local/bin/tectonic``, or env ``TECTONIC``). Fonts
    (Latin Modern Roman / Math / Mono) come from the Tectonic TeX bundle.

Preamble: the canonical docs/templates/MANUSCRIPT_PREAMBLE.tex (MANUSCRIPT_PROTOCOL §2.3), read verbatim; this
script only substitutes __TITLE__ and appends a few typesetting-only additions (see PREAMBLE_EXTRA).

Pre-typeset lint gate (§2.3 item 6), run before Tectonic; any failure aborts the build:
  (i) author "Oliver J. Rimington" present, no "placeholder"; (ii) Abstract has exactly Motivation / Results /
  Conclusion run-in labels, no Availability block, <= 275 words; (iii) no process/governance tokens in the
  Abstract (and, stricter than the gate, none in Results); (iv) no inline backticks in body prose (Abstract to
  Methods; Code and Data Availability, Extended Data and Supplementary Material may name repository files);
  (v) no bold inside body paragraphs; (vi) no "Figure Captions" / "Figure Legends" section.

Typography (docs/MANUSCRIPT_PROTOCOL.md §2.2), enforced here rather than by editing the source:
  * one body typeface (Latin Modern Roman, Roman + italic) with matching Latin Modern Math;
  * bold only in headings, table/figure titles, structured Abstract labels and table cells; a bold run-in label
    at the start of a list item in body text is set in italic instead;
  * monospace only for literal paths, file names, URLs, CLI commands/flags, package names and commit hashes;
    any other inline code span (internal labels such as split or steer names) is set in the body typeface;
  * main figures go on their own full-width page (template macro \fullpagefigure, 15-mm margins) at the next
    page break after the paragraph that first cites them, at their native 180-mm width, so the baked-in legends
    keep their designed point size; Extended Data figures open the Extended Data section, before Extended Data
    Note 1; tables with nine or more columns are set on rotated (landscape) pages.

Usage:  python3 scripts/build_manuscript_pdf.py [--keep-tex]
"""
from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unicodedata
from pathlib import Path

from markdown_it import MarkdownIt

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "manuscript" / "draft.md"
OUT = REPO / "manuscript" / "weft_phase_manuscript.pdf"
FIG = REPO / "figures"
MAIN_FIGS = {1: "fig1_mechanism", 2: "fig2_panorama", 3: "fig3_paired_causal", 4: "fig4_cancer_cfdna_germline"}
ED_FIGS = {1: "edfig1_governance", 2: "edfig2_power", 3: "edfig3_locked_curves", 4: "edfig4_mechanistic_controls"}
TEMPLATE = REPO / "docs" / "templates" / "MANUSCRIPT_PREAMBLE.tex"
AUTHOR = "Oliver J. Rimington"
FIG_W_MM = 180  # native composite width (figstyle_phase.FIG_W)
LANDSCAPE_MIN_COLS = 9
CLI_WORDS = {"demo", "scan", "overlay", "check-dyads", "weft-phase", "weft_phase"}

# ------------------------------------------------------------------------------------------- math protection
MATH: list[str] = []


def _stash(m: re.Match, display: bool) -> str:
    MATH.append(m.group(1).strip())
    tag = f"QMATH{'D' if display else 'I'}{len(MATH) - 1:04d}Q"
    return f"\n\n{tag}\n\n" if display else tag


def protect_math(text: str) -> str:
    text = re.sub(r"\$\$(.+?)\$\$", lambda m: _stash(m, True), text, flags=re.S)
    return re.sub(r"(?<![\\$])\$([^$\n]+?)\$", lambda m: _stash(m, False), text)


def restore_math(s: str) -> str:
    s = re.sub(r"QMATHI(\d{4})Q", lambda m: "$" + MATH[int(m.group(1))] + "$", s)
    return s


# ------------------------------------------------------------------------------------------- inline rendering
SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
           "{": r"\{", "}": r"\}", "^": r"\textasciicircum{}", "~": r"$\sim$"}
URL_RE = re.compile(r"https?://[^\s)]+[^\s).,;:]")


SUB = {chr(0x2080 + i): str(i) for i in range(10)}
SUP = {"\u00b9": "1", "\u00b2": "2", "\u00b3": "3", **{chr(0x2070 + i): str(i) for i in (0, 4, 5, 6, 7, 8, 9)}}


def esc_char(c: str) -> str:
    if c == "_":
        return r"\_\hspace{0pt}"  # long repository identifiers may break after an underscore
    if c in SPECIAL:
        return SPECIAL[c]
    if c in SUB:
        return rf"\ensuremath{{_{{{SUB[c]}}}}}"
    if c in SUP:
        return rf"\ensuremath{{^{{{SUP[c]}}}}}"
    # Latin Modern Roman has no Greek and lacks some math symbols (<=, >=, x, +-, arrows, set signs): take them
    # from the matching Latin Modern Math font so text and math share one design
    if ord(c) > 127 and (unicodedata.category(c) == "Sm" or 0x370 <= ord(c) <= 0x3FF):
        return rf"\ensuremath{{{c}}}"
    return c


def esc(s: str) -> str:
    return "".join(esc_char(c) for c in s)


DOI_RE = re.compile(r"doi:(10\.\S+[^\s.,;])")


def text_out(s: str) -> str:
    if DOI_RE.search(s):
        parts, pos = [], 0
        for m in DOI_RE.finditer(s):
            parts.append(text_out(s[pos:m.start()]))
            parts.append(r"\href{https://doi.org/" + m.group(1) + r"}{doi:\nolinkurl{" + m.group(1) + "}}")
            pos = m.end()
        return "".join(parts) + text_out(s[pos:])
    out, pos = [], 0
    for m in URL_RE.finditer(s):
        out.append(esc(s[pos:m.start()]))
        out.append(r"\url{" + m.group(0) + "}")
        pos = m.end()
    out.append(esc(s[pos:]))
    return restore_math("".join(out))


def is_literal_code(c: str) -> bool:
    return bool(re.search(r"[A-Za-z_]/", c) or c.endswith("/") or re.search(r"\.[A-Za-z]{2,4}$", c) or c.startswith("-") or c in CLI_WORDS
                or c.startswith("weft-phase ") or re.fullmatch(r"[0-9a-f]{7,64}", c))


def code_out(c: str) -> str:
    if is_literal_code(c):
        return r"\nolinkurl{" + c.replace("{", "").replace("}", "") + "}"
    return text_out(c)  # internal label: body typeface (§2.2 rule 2)


def inline(children, ctx: str = "body") -> str:
    """ctx: body | heading | table | abstract.  Returns LaTeX."""
    out: list[str] = []
    bold_ok = ctx in ("heading", "table", "abstract")
    first = True
    for t in children:
        if t.type == "text":
            out.append(text_out(t.content))
        elif t.type in ("softbreak",):
            out.append(" ")
        elif t.type == "hardbreak":
            out.append(r"\\ ")
        elif t.type == "em_open":
            out.append(r"\textit{")
        elif t.type == "em_close":
            out.append("}")
        elif t.type == "strong_open":
            out.append(r"\textbf{" if bold_ok else r"\textit{")
            if not bold_ok and not first:
                raise SystemExit("bold-for-emphasis inside body prose (§2.2 rule 3): " +
                                 "".join(c.content for c in children)[:120])
        elif t.type == "strong_close":
            out.append("}")
        elif t.type == "code_inline":
            out.append(code_out(t.content))
        elif t.type == "link_open":
            out.append(r"\href{" + t.attrGet("href") + "}{")
        elif t.type == "link_close":
            out.append("}")
        elif t.type == "html_inline":
            out.append(esc(t.content))
        else:
            raise SystemExit(f"unhandled inline token {t.type}")
        if not (t.type == "text" and not t.content.strip()):
            first = False
    return "".join(out)


def plain_len(children) -> int:
    s = "".join(c.content for c in children if c.type in ("text", "code_inline"))
    s = re.sub(r"QMATHI(\d{4})Q", lambda m: re.sub(r"\\[a-z]+|[{}_^ ]", "", MATH[int(m.group(1))]), s)
    return len(s)


# ------------------------------------------------------------------------------------------- tables
def render_table(rows, aligns, landscape: bool) -> str:
    ncol = len(aligns)
    lens = [[plain_len(c) for c in r] for r in rows]

    def tokens(c) -> list[str]:
        txt = "".join(x.content for x in c if x.type in ("text", "code_inline"))
        txt = re.sub(r"QMATHI(\d{4})Q", lambda m: re.sub(r"\\[a-z]+|[{}_^ ]", "", MATH[int(m.group(1))]), txt)
        return txt.split() or [""]

    min_tok = [max(len(w) for r in rows for w in tokens(r[j])) for j in range(ncol)]
    width_mm = 249.0 if landscape else 162.0
    for size, pt in ((r"\small", 10.0), (r"\footnotesize", 9.0), (r"\scriptsize", 8.0)):
        if size == r"\small" and (landscape or ncol >= 6):
            continue
        char_mm = 0.50 * pt * 0.3528  # mean glyph advance of Latin Modern Roman ~0.50 em
        cap = width_mm / char_mm - ncol * 6 * 0.3528 / char_mm  # minus 2 x 3pt tabcolsep per column
        need = [t + 1.0 for t in min_tok]
        if sum(need) <= 0.92 * cap:
            break
    weights = []
    for j in range(ncol):
        body = sorted(l[j] for l in lens[1:]) or [0]
        p90 = body[min(len(body) - 1, int(0.9 * len(body)))]
        weights.append(max(min(max(p90, 0.6 * lens[0][j]), 60), 3.0) ** 0.85)
    spare = cap - sum(need)
    chars = [need[j] + spare * weights[j] / sum(weights) for j in range(ncol)]
    tot = sum(chars)
    weights = chars
    spec = []
    for j, a in enumerate(aligns):
        frac = weights[j] / tot
        just = {"right": r"\raggedleft", "center": r"\centering"}.get(a, r"\raggedright")
        spec.append(rf">{{{just}\arraybackslash}}p{{\dimexpr {frac:.4f}\linewidth-2\tabcolsep\relax}}")
    lines = [size, r"\setlength{\tabcolsep}{3pt}\renewcommand{\arraystretch}{1.15}",
             r"\begin{longtable}{@{}" + "".join(spec) + "@{}}", r"\toprule"]
    head = " & ".join(r"\textbf{" + inline(c, "table") + "}" for c in rows[0]) + r" \\"
    lines += [head, r"\midrule", r"\endfirsthead", r"\toprule", head, r"\midrule", r"\endhead",
              r"\bottomrule", r"\endlastfoot"]
    for r in rows[1:]:
        lines.append(" & ".join(inline(c, "table") for c in r) + r" \\")
    lines += [r"\end{longtable}", r"\normalsize"]
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------- figures
def fig_block(stem: str, label: str, defer: bool, toc_extra: str = "") -> str:
    """Full-width figure page via the template's \\fullpagefigure. ``defer``: at the next natural page break
    (afterpage), so the text page before it is not cut short."""
    pdf = FIG / f"{stem}.pdf"
    assert pdf.exists(), pdf
    toc = rf"\addcontentsline{{toc}}{{subsection}}{{{label}}}"
    if toc_extra:
        toc = toc_extra + toc
    page = rf"\fullpagefigurelabelled{{{pdf}}}{{{toc}}}"
    return rf"\afterpage{{{page}}}" if defer else page


# ------------------------------------------------------------------------------------------- document
FONT_FILES = {
    r"\setmainfont{Latin Modern Roman}":
        r"\setmainfont{lmroman10}[Extension=.otf,UprightFont=*-regular,ItalicFont=*-italic,BoldFont=*-bold,"
        r"BoldItalicFont=*-bolditalic]",
    r"\setmathfont{Latin Modern Math}": r"\setmathfont{latinmodern-math.otf}",
    r"\setmonofont{Latin Modern Mono}[Scale=MatchLowercase]":
        r"\setmonofont{lmmono10}[Extension=.otf,UprightFont=*-regular,ItalicFont=*-italic,Scale=MatchLowercase]",
}
# amssymb redefines symbols that unicode-math already provides (\eth ...) and halts XeLaTeX; unicode-math covers
# every AMS symbol, so the template's amssymb is dropped at build time (template bug reported, file left untouched)
TEMPLATE_FIXES = {r"\usepackage{amsmath,amssymb}": r"\usepackage{amsmath}"}

# typesetting-only additions appended after the canonical template (no change to its fonts, margins or links)
PREAMBLE_EXTRA = r"""
\AtBeginDocument{\renewcommand{\mathbf}{\symbfup}\renewcommand{\boldsymbol}{\symbfit}}
\usepackage{afterpage}
\usepackage[hyphens]{xurl}
\setlength{\emergencystretch}{4em}\tolerance=1500
\setlength{\LTpre}{4pt}\setlength{\LTpost}{6pt}
\hypersetup{bookmarksnumbered=false,pdfproducer={}}
\pagestyle{plain}
"""


def preamble(title: str) -> str:
    tpl = TEMPLATE.read_text()
    assert "__TITLE__" in tpl and f"pdfauthor={{{AUTHOR}}}" in tpl
    assert "\\usepackage{lineno}" not in tpl and "\\linenumbers" not in tpl  # no margin line numbers
    # Tectonic's bundle resolves fonts by file, not by family name: load the very same Latin Modern faces by file
    for fam, spec in {**FONT_FILES, **TEMPLATE_FIXES}.items():
        assert fam in tpl, fam
        tpl = tpl.replace(fam, spec)
    # same page as the template's \fullpagefigure, plus a bookmark anchor placed ON the figure page (an anchor set
    # before the macro's \clearpage would itself fill a page and ship a blank one)
    geo = re.search(r"\\newgeometry\{[^}]*\}", tpl).group(0)
    gfx = re.search(r"\\includegraphics\[[^\]]*\]\{#1\}", tpl).group(0)
    # two baselines of slack: a full-\textheight image plus the center environment's skips overflows tall figures
    # onto an extra, blank page
    gfx = gfx.replace(r"height=\textheight", r"height=\dimexpr\textheight-2\baselineskip\relax")
    labelled = (r"\newcommand{\fullpagefigurelabelled}[2]{\clearpage" + geo + r"\thispagestyle{plain}"
                r"\vspace*{\fill}{\centering\phantomsection#2" + gfx + r"\par}\vspace*{\fill}"
                r"\clearpage\restoregeometry}" + "\n")
    return tpl.replace("__TITLE__", title) + PREAMBLE_EXTRA + labelled + "\\begin{document}\n"


# ------------------------------------------------------------------------------------------- §2.3 lint gate
ABSTRACT_FORBIDDEN = [r"pre-regist", r"cryptograph", r"single-shot", r"single-pass", r"unseal", r"VAL_DEV",
                      r"VAULT_FINAL", r"intermediate validation", r"post-audit", r"retir.*hypothesis"]
RESULTS_FORBIDDEN = ABSTRACT_FORBIDDEN + [r"locked test", r"validation holdout", r"falsification gate", r"\bretir"]


def section(raw: str, start: str, stop: str) -> str:
    a = raw.index(start)
    b = raw.index(stop, a + len(start))
    return raw[a:b]


def lint(raw: str) -> list[str]:
    errs: list[str] = []
    head = raw[:raw.index("## Abstract")]
    if AUTHOR not in head:
        errs.append(f"(i) author '{AUTHOR}' missing from the title block")
    if re.search(r"placeholder", raw, re.I):
        errs.append("(i) 'placeholder' string present")
    if not re.search(r"\b\d{1,2} (January|February|March|April|May|June|July|August|September|October|November|"
                     r"December) \d{4}\b", head):
        errs.append("(i) date missing from the title block")
    ab = section(raw, "## Abstract", "\n## ")
    labels = re.findall(r"^\*\*([A-Za-z ]+):\*\*", ab, re.M)
    if labels != ["Motivation", "Results", "Conclusion"]:
        errs.append(f"(ii) Abstract labels are {labels}, need Motivation / Results / Conclusion")
    if "Availability" in ab:
        errs.append("(ii) Availability block inside the Abstract")
    words = len(re.sub(r"[*#`$]|^-+$", " ", ab.replace("## Abstract", ""), flags=re.M).split())
    if words > 275:
        errs.append(f"(ii) Abstract has {words} words (> 275)")
    for pat in ABSTRACT_FORBIDDEN:
        if re.search(pat, ab, re.I):
            errs.append(f"(iii) forbidden token /{pat}/ in the Abstract")
    res = section(raw, "## 2. Results", "\n## 3. Discussion")
    res_prose = "\n".join(ln for ln in res.splitlines() if not ln.startswith(("|", "#")))
    for pat in RESULTS_FORBIDDEN:
        for m in re.finditer(pat, res_prose, re.I):
            errs.append(f"(iii+) process token /{pat}/ in Results: ...{res_prose[max(0, m.start() - 40):m.end() + 20]}...")
    body = section(raw, "## Abstract", "\n## Code and Data Availability")
    body = re.sub(r"```.*?```", "", body, flags=re.S)
    prose = [ln for ln in body.splitlines() if ln.strip() and not ln.startswith(("|", "#"))]
    for ln in prose:
        if "`" in ln:
            errs.append(f"(iv) inline backtick in body prose: {ln[:90]}")
        txt = re.sub(r"^\*\*(Motivation|Results|Conclusion):\*\*", "", ln)
        if "**" in txt:
            errs.append(f"(v) bold inside a body paragraph: {ln[:90]}")
    if re.search(r"^#+\s*Figure (Captions|Legends)", raw, re.M | re.I):
        errs.append("(vi) duplicate Figure Captions / Legends section")
    order = ["## Abstract", "## 1. Introduction", "## 2. Results", "## 3. Discussion", "## 4. Methods",
             "## Code and Data Availability", "## References", "## Extended Data", "## Supplementary Material"]
    pos = [raw.find(h + "\n") for h in order]
    if -1 in pos or pos != sorted(pos):
        errs.append(f"(order) section order must be {order}")
    return errs


def build_tex() -> str:
    raw = SRC.read_text()
    errs = lint(raw)
    if errs:
        sys.stderr.write("\n".join("lint: " + e for e in errs) + "\n")
        raise SystemExit(f"§2.3 pre-typeset lint gate failed ({len(errs)} issue(s))")
    print("lint: §2.3 gate passed (author/date, abstract structure and length, process tokens, backticks, bold, "
          "captions, section order)")
    md = MarkdownIt("commonmark", {"typographer": True}).enable(["table", "smartquotes"])
    toks = md.parse(protect_math(raw))

    blocks: list[dict] = []  # each: {kind, tex, ...}
    i = 0
    list_stack: list[str] = []
    in_refs = False
    item_first_inline = False
    while i < len(toks):
        t = toks[i]
        if t.type == "heading_open":
            lvl = int(t.tag[1])
            inl = toks[i + 1]
            txt = inline(inl.children, "heading")
            plain = "".join(c.content for c in inl.children)
            in_refs = plain.strip().endswith("References")
            blocks.append(dict(kind="heading", level=lvl, tex=txt, plain=restore_math(esc(plain))))
            i += 3
            continue
        if t.type == "paragraph_open":
            inl = toks[i + 1]
            content = inl.content.strip()
            if re.fullmatch(r"QMATHD\d{4}Q", content):
                blocks.append(dict(kind="para", tex=r"\[" + MATH[int(content[6:10])] + r"\]", plain=""))
            else:
                ctx = "abstract" if re.match(r"\*\*(Motivation|Results|Conclusion):\*\*", content) else "body"
                tex = inline(inl.children, ctx)
                if list_stack and item_first_inline and content.startswith("**"):
                    pass  # bold run-in label of a list item was converted to italic by inline()
                item_first_inline = False
                blocks.append(dict(kind="para", tex=tex, plain=content, in_list=bool(list_stack), refs=in_refs))
            i += 3
            continue
        if t.type in ("bullet_list_open", "ordered_list_open"):
            env = "itemize" if t.type == "bullet_list_open" else "enumerate"
            if in_refs and env == "itemize":
                blocks.append(dict(kind="raw", tex=r"\begingroup\small\setlength{\parskip}{2pt}"))
                list_stack.append("refs")
            else:
                blocks.append(dict(kind="raw", tex=rf"\begin{{{env}}}"))
                list_stack.append(env)
            i += 1
            continue
        if t.type in ("bullet_list_close", "ordered_list_close"):
            env = list_stack.pop()
            blocks.append(dict(kind="raw", tex=r"\par\endgroup" if env == "refs" else rf"\end{{{env}}}"))
            i += 1
            continue
        if t.type == "list_item_open":
            blocks.append(dict(kind="raw", tex=r"\par\hangindent=1.5em\hangafter=1\noindent"
                               if list_stack and list_stack[-1] == "refs" else r"\item"))
            item_first_inline = True
            i += 1
            continue
        if t.type == "list_item_close":
            i += 1
            continue
        if t.type == "hr":
            i += 1
            continue
        if t.type == "table_open":
            rows, aligns, j = [], [], i + 1
            while toks[j].type != "table_close":
                tj = toks[j]
                if tj.type == "tr_open":
                    rows.append([])
                elif tj.type in ("th_open", "td_open"):
                    if tj.type == "th_open":
                        style = tj.attrGet("style") or ""
                        aligns.append("right" if "right" in style else "center" if "center" in style else "left")
                    rows[-1].append(toks[j + 1].children)
                j += 1
            ncol = len(aligns)
            assert all(len(r) == ncol for r in rows), "ragged table"
            blocks.append(dict(kind="table", rows=rows, aligns=aligns, ncol=ncol))
            i = j + 1
            continue
        raise SystemExit(f"unhandled block token {t.type} at line {t.map}")

    # ---- group landscape tables with their heading/caption blocks
    out: list[str] = []
    title = None
    pending_fig = {n: False for n in MAIN_FIGS}
    placed: set[int] = set()
    cited: set[int] = set()
    emitted: list[dict] = []
    for b in blocks:
        emitted.append(b)
    k = 0
    seq: list = []
    absorb = False
    while k < len(emitted):
        b = emitted[k]
        if b["kind"] == "table" and b["ncol"] >= LANDSCAPE_MIN_COLS:
            # pull back preceding heading(s) + caption paragraphs into the landscape page, climbing through every
            # enclosing heading that has no text of its own (e.g. "Supplementary Material" > "Table S1" > "Part A")
            grab = []
            while seq and seq[-1]["kind"] in ("para", "heading") and not seq[-1].get("in_list"):
                prev = seq.pop()
                grab.insert(0, prev)
                if prev["kind"] == "heading":
                    while seq and seq[-1]["kind"] == "heading" and seq[-1]["level"] < grab[0]["level"]:
                        grab.insert(0, seq.pop())
                    break
            seq.append(dict(kind="landscape", inner=grab + [b]))
            absorb = True
        elif absorb and b["kind"] == "para" and not b.get("in_list"):
            seq[-1]["inner"].append(b)  # a note after a rotated table stays on its page
        else:
            absorb = False
            seq.append(b)
        k += 1

    def heading_tex(b) -> str:
        if b["level"] == 1:
            return ""
        cmd = {2: "section", 3: "subsection", 4: "subsubsection"}[b["level"]]
        toc = {2: "section", 3: "subsection", 4: "subsubsection"}[b["level"]]
        return rf"\{cmd}*{{{b['tex']}}}\phantomsection\addcontentsline{{toc}}{{{toc}}}{{{b['plain']}}}"

    def block_tex(b, landscape=False) -> str:
        if b["kind"] == "heading":
            return heading_tex(b)
        if b["kind"] in ("para", "raw"):
            return b["tex"]
        if b["kind"] == "table":
            return render_table(b["rows"], b["aligns"], landscape)
        raise AssertionError(b)

    fig_re = {n: re.compile(rf"(?<!Data )(?<!Supplementary )(Figure|Fig\.)\s*{n}(?![0-9])") for n in MAIN_FIGS}
    in_results = False
    ed_done = False
    front = False
    front_lines: list[dict] = []
    for b in seq:
        if b["kind"] == "heading" and b["level"] == 1:
            title = b
            front = True
            continue
        if front:
            if b["kind"] == "para" and not b.get("in_list"):
                front_lines.append(b)
                continue
            assert [x["plain"] for x in front_lines][:1] == [AUTHOR], "title block must be: author, then date"
            assert len(front_lines) == 2, front_lines
            out.append(r"\preprinttitleblock{" + title["tex"] + "}{" + front_lines[1]["tex"] + "}")
            out.append("%PROV%")
            front = False
        if b["kind"] == "heading" and b["level"] == 2:
            in_results = in_results or b["plain"].startswith("2. Results")
            in_results = in_results and not b["plain"].startswith("3. Discussion")
            if b["plain"].startswith(("References", "Supplementary Material")):
                out.append(r"\clearpage")
            if b["plain"] == "Extended Data" and not ed_done:
                # no stand-alone heading page: the section bookmark sits on the first Extended Data figure page,
                # and each figure carries its own "Extended Data Fig. N |" title in its baked-in legend
                for n, stem in ED_FIGS.items():
                    extra = r"\addcontentsline{toc}{section}{Extended Data}" if n == min(ED_FIGS) else ""
                    out.append(fig_block(stem, f"Extended Data Fig. {n}", defer=False, toc_extra=extra))
                ed_done = True
                continue
        if b["kind"] == "landscape":
            out.append(r"\begin{landscape}")
            out.extend(block_tex(x, landscape=True) for x in b["inner"])
            out.append(r"\end{landscape}")
            continue
        out.append(block_tex(b))
        if b["kind"] == "para" and in_results:
            # each figure after its first citation, but never ahead of a lower-numbered figure
            cited.update(n for n in MAIN_FIGS if fig_re[n].search(b["plain"]))
            for n, stem in MAIN_FIGS.items():
                if n in placed:
                    continue
                if n not in cited:
                    break
                out.append(fig_block(stem, f"Figure {n}", defer=True))
                placed.add(n)
    assert placed == set(MAIN_FIGS), f"main figures never cited in Results: {set(MAIN_FIGS) - placed}"
    assert ed_done, "Extended Data figures not placed"
    assert title is not None
    head = sha_src = hashlib.sha256(SRC.read_bytes()).hexdigest()[:12]
    commit = subprocess.run(["git", "-C", str(REPO), "log", "-1", "--format=%h %cs", "--", str(SRC)],
                            capture_output=True, text=True, check=True).stdout.strip()
    prov = (r"\begin{center}\footnotesize\color{black!60} Typeset from \nolinkurl{manuscript/draft.md} (last changed in commit "
            + esc(commit) + r"; source SHA-256 " + head + r"\ldots) by \nolinkurl{scripts/build_manuscript_pdf.py}."
            r"\end{center}")
    del sha_src
    body = "\n\n".join(out)
    assert body.count("%PROV%") == 1
    body = body.replace("%PROV%", prov)
    tex = preamble(title["plain"]) + body + "\n\\end{document}\n"
    assert "QMATH" not in tex, "unrestored math placeholder"
    return tex


def find_tectonic() -> str:
    for c in (os.environ.get("TECTONIC"), shutil.which("tectonic"), str(Path.home() / ".local/bin/tectonic")):
        if c and Path(c).exists():
            return c
    raise SystemExit("tectonic not found (set TECTONIC=/path/to/tectonic)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep-tex", action="store_true", help="also write manuscript/weft_phase_manuscript.tex")
    a = ap.parse_args()
    tex = build_tex()
    env = dict(os.environ, SOURCE_DATE_EPOCH="1796860800", TZ="UTC")  # fixed timestamp -> reproducible PDF
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "weft_phase_manuscript.tex"
        p.write_text(tex)
        if a.keep_tex:
            OUT.with_suffix(".tex").write_text(tex)
        r = subprocess.run([find_tectonic(), "-X", "compile", "-Z", "deterministic-mode", "--keep-logs", p.name],
                           cwd=td, capture_output=True, text=True, env=env)
        log = r.stdout + r.stderr
        if r.returncode != 0:
            sys.stderr.write(log[-6000:])
            raise SystemExit("tectonic failed")
        bad = [ln for ln in log.splitlines() if "Missing character" in ln or "Overfull \\hbox" in ln and "pt too wide" in ln]
        missing = [ln for ln in bad if "Missing character" in ln]
        if missing:
            sys.stderr.write("\n".join(sorted(set(missing))[:20]) + "\n")
            raise SystemExit("missing glyphs in the chosen fonts")
        for ln in sorted(set(bad))[:40]:
            print("warn:", ln.strip())
        shutil.copyfile(Path(td) / "weft_phase_manuscript.pdf", OUT)
    print(f"wrote {OUT.relative_to(REPO)} ({OUT.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
