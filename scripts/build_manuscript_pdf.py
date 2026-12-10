#!/usr/bin/env python3
"""Build the single publication PDF (Mode C M6.5): manuscript/draft.md + figures -> manuscript/weft_phase_manuscript.pdf.

Deterministic. Converts the Markdown manuscript to LaTeX (XeTeX) and compiles it with Tectonic.

Requirements
  * Python >= 3.10 with ``markdown-it-py`` (CommonMark + GFM tables).
  * Tectonic >= 0.15 (``tectonic`` on PATH, or ``~/.local/bin/tectonic``, or env ``TECTONIC``). Fonts
    (STIX Two Text / STIX Two Math, DejaVu Sans Mono) come from the Tectonic TeX bundle.

Typography (docs/MANUSCRIPT_PROTOCOL.md §2.2), enforced here rather than by editing the source:
  * one body typeface (STIX Two Text, Roman + italic) with matching STIX Two Math;
  * bold only in headings, table/figure titles, structured Abstract labels and table cells; a bold run-in label
    at the start of a list item in body text is set in italic instead;
  * monospace only for literal paths, file names, URLs, CLI commands/flags, package names and commit hashes;
    any other inline code span (internal labels such as split or steer names) is set in the body typeface;
  * main figures are full-page floats placed after the paragraph that first cites them, at their native
    180-mm width, so the baked-in legends keep their designed point size; Extended Data figures follow
    Extended Data Note 1; tables with nine or more columns are set on rotated (landscape) pages.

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
ED_FIGS = {1: "edfig1_governance", 2: "edfig2_power"}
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


def esc(s: str) -> str:
    # non-ASCII math symbols (<=, >=, x, +-, arrows, set signs) are absent from STIX Two Text: take them from the
    # matching STIX Two Math font so text and math share one design
    return "".join(SPECIAL.get(c, rf"\ensuremath{{{c}}}" if ord(c) > 127 and unicodedata.category(c) == "Sm" else c)
                   for c in s)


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
    width_mm = 257.0 if landscape else 170.0
    for size, pt in ((r"\small", 10.0), (r"\footnotesize", 9.0), (r"\scriptsize", 8.0)):
        if size == r"\small" and (landscape or ncol >= 6):
            continue
        char_mm = 0.50 * pt * 0.3528  # mean glyph advance of STIX Two Text ~0.50 em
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
def fig_block(stem: str, label: str) -> str:
    pdf = FIG / f"{stem}.pdf"
    assert pdf.exists(), pdf
    return "\n".join([
        r"\begin{figure}[p]", r"\centering",
        rf"\makebox[\textwidth][c]{{\includegraphics[width={FIG_W_MM}mm,height=\dimexpr\textheight-2\baselineskip\relax,keepaspectratio]{{{pdf}}}}}",
        rf"\phantomsection\addcontentsline{{toc}}{{subsection}}{{{label}}}",
        r"\end{figure}"])


# ------------------------------------------------------------------------------------------- document
PREAMBLE = r"""
\documentclass[11pt]{article}
\usepackage[a4paper,left=20mm,right=20mm,top=17mm,bottom=20mm,footskip=9mm]{geometry}
\usepackage{amsmath}
\usepackage{fontspec}
\usepackage[bold-style=ISO]{unicode-math}
\setmainfont{STIXTwoText}[Extension=.otf,UprightFont=*-Regular,ItalicFont=*-Italic,BoldFont=*-Bold,BoldItalicFont=*-BoldItalic]
\setmathfont{STIXTwoMath-Regular.otf}
\setmonofont{DejaVuSansMono.ttf}[Scale=MatchLowercase,ItalicFont=DejaVuSansMono-Oblique.ttf]
\AtBeginDocument{\renewcommand{\mathbf}{\symbfup}\renewcommand{\boldsymbol}{\symbfit}}
\usepackage{graphicx,longtable,booktabs,array,pdflscape,enumitem,microtype}
\usepackage[hyphens]{xurl}
\urlstyle{tt}
\usepackage{titlesec}
\titleformat{\section}{\normalfont\large\bfseries}{}{0pt}{}
\titleformat{\subsection}{\normalfont\normalsize\bfseries}{}{0pt}{}
\titleformat{\subsubsection}{\normalfont\normalsize\itshape}{}{0pt}{}
\titlespacing*{\section}{0pt}{14pt plus 3pt}{5pt}
\titlespacing*{\subsection}{0pt}{10pt plus 2pt}{3pt}
\titlespacing*{\subsubsection}{0pt}{8pt plus 2pt}{2pt}
\setlength{\parindent}{0pt}
\setlength{\emergencystretch}{4em}\tolerance=1500
\setlength{\parskip}{4.5pt plus 1pt}
\linespread{1.12}
\setlength{\LTpre}{4pt}\setlength{\LTpost}{6pt}
\setlist{itemsep=2pt,topsep=3pt,leftmargin=1.6em}
\renewcommand{\floatpagefraction}{0.6}
\usepackage[hidelinks,bookmarksnumbered=false,pdfcreator={},pdfproducer={}]{hyperref}
\hypersetup{pdftitle={%TITLE%}}
\pagestyle{plain}
\begin{document}
"""


def build_tex() -> str:
    raw = SRC.read_text()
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
                ctx = "abstract" if re.match(r"\*\*(Motivation|Results|Availability):\*\*", content) else "body"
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
    while k < len(emitted):
        b = emitted[k]
        if b["kind"] == "table" and b["ncol"] >= LANDSCAPE_MIN_COLS:
            # pull back preceding heading(s) + caption paragraphs into the landscape page
            grab = []
            while seq and seq[-1]["kind"] in ("para", "heading") and not seq[-1].get("in_list"):
                prev = seq.pop()
                grab.insert(0, prev)
                if prev["kind"] == "heading":
                    if seq and seq[-1]["kind"] == "heading" and seq[-1]["level"] < prev["level"]:
                        grab.insert(0, seq.pop())
                    break
            seq.append(dict(kind="landscape", inner=grab + [b]))
        else:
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
    for b in seq:
        if b["kind"] == "heading" and b["level"] == 1:
            title = b
            out.append(r"\begin{center}{\LARGE\bfseries " + b["tex"] + r"\par}\end{center}")
            continue
        if b["kind"] == "heading" and b["level"] == 2:
            in_results = in_results or b["plain"].startswith("2. Results")
            if b["plain"].startswith("Supplementary Tables") and not ed_done:
                out.append(r"\clearpage\section*{Extended Data Figures}"
                           r"\addcontentsline{toc}{section}{Extended Data Figures}")
                for n, stem in ED_FIGS.items():
                    out.append(fig_block(stem, f"Extended Data Fig. {n}"))
                out.append(r"\clearpage")
                ed_done = True
            if b["plain"].startswith(("5. Main Tables", "7. References", "Extended Data Note", "Supplementary")):
                out.append(r"\clearpage")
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
                out.append(fig_block(stem, f"Figure {n}"))
                placed.add(n)
    assert placed == set(MAIN_FIGS), f"main figures never cited in Results: {set(MAIN_FIGS) - placed}"
    assert ed_done, "Extended Data figures not placed"
    assert title is not None
    head = sha_src = hashlib.sha256(SRC.read_bytes()).hexdigest()[:12]
    commit = subprocess.run(["git", "-C", str(REPO), "log", "-1", "--format=%h %cs", "--", str(SRC)],
                            capture_output=True, text=True, check=True).stdout.strip()
    prov = (r"\begin{center}\small Manuscript typeset from \nolinkurl{manuscript/draft.md} (last changed in commit "
            + esc(commit) + r"; source SHA-256 " + head + r"\ldots) by \nolinkurl{scripts/build_manuscript_pdf.py}."
            r"\end{center}")
    del sha_src
    body = "\n\n".join(out)
    body = body.replace(r"\end{center}", r"\end{center}" + "\n" + prov, 1)
    tex = PREAMBLE.replace("%TITLE%", title["plain"]) + body + "\n\\end{document}\n"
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
