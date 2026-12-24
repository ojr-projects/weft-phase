#!/usr/bin/env python3
"""Build the single publication PDF (Mode C M6.5): manuscript/draft.md + figures -> manuscript/corduroy_manuscript.pdf.

Deterministic. Converts the Markdown manuscript to LaTeX (XeTeX) and compiles it with Tectonic.

Requirements
  * Python >= 3.12 with ``markdown-it-py`` (CommonMark + GFM tables); ``pdftotext`` and ``pdfinfo`` (poppler).
  * Tectonic >= 0.15 (``tectonic`` on PATH, or ``~/.local/bin/tectonic``, or env ``TECTONIC``). Fonts
    (Latin Modern Roman / Math / Mono) come from the Tectonic TeX bundle.

Preamble: the canonical docs/templates/MANUSCRIPT_PREAMBLE.tex (MANUSCRIPT_PROTOCOL §2.3), read verbatim; this
script only substitutes __TITLE__ and appends a few typesetting-only additions (see PREAMBLE_EXTRA).

Lint gate (§2.3 item 6 and §2.4 item 8); any failure aborts the build and leaves the previous PDF in place:
  * source lint, before compiling: author/date, Abstract structure and length, process tokens anywhere in the
    paper, exact model versions, backticks, bold in prose, duplicate captions, section order, GitHub URL,
    e-notation, raw underscores, table order / titles / citations, reference format and citation order, spelling;
  * table lint, on the generated LaTeX: m{...} body columns only, \\busyrowsep on every wrapped table;
  * output lint, on the text of the compiled PDF (figure legends included): process tokens, e-notation, raw
    underscores, author metadata, each figure present exactly once.
The repository process diagram is never embedded.

Typography (docs/MANUSCRIPT_PROTOCOL.md §2.2), enforced here rather than by editing the source:
  * one body typeface (Latin Modern Roman, Roman + italic) with matching Latin Modern Math;
  * bold only in headings, table titles, structured Abstract labels and table headers;
  * monospace only for literal paths and URLs;
  * main figures go on their own full-width page right after the text page that first cites them,
    at their native 180-mm width, so the baked-in legends keep their designed point size;
  * main tables float to a page top; each Supplementary table is one unbroken block with its title and note.

Usage:  python3 scripts/build_manuscript_pdf.py [--keep-tex]
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unicodedata
from datetime import date
from pathlib import Path

from markdown_it import MarkdownIt

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "manuscript" / "draft.md"
OUT = REPO / "manuscript" / "corduroy_manuscript.pdf"
FIG = REPO / "figures"
MAIN_FIGS = {1: "fig1_engine_ktwins", 2: "fig2_pandomain_rotational", 3: "fig3_crossphylum_cfdna",
             4: "fig4_translational_pol2", 5: "fig5_diagnostics_gc_donor"}
N_TABLES, N_SUPP_TABLES = 2, 7
TEMPLATE = REPO / "docs" / "templates" / "MANUSCRIPT_PREAMBLE.tex"
AUTHOR = "Oliver J. Rimington"
AVAIL, REFS, SUPP = "## Code and Data Availability", "## References", "## Supplementary Material"
FIG_W_MM = 180  # native composite width (figstyle_phase.FIG_W)
LANDSCAPE_MIN_COLS = 9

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
    return re.sub(r"QMATHI(\d{4})Q", lambda m: "$" + tex_math(MATH[int(m.group(1))]) + "$", s)


def tex_math(m: str) -> str:
    return re.sub(r"(?<=\d),(?=\d{3}(?!\d))", "{,}", m)  # 1,400 is one number, not a list


# ------------------------------------------------------------------------------------------- inline rendering
SPECIAL = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_",
           "{": r"\{", "}": r"\}", "^": r"\textasciicircum{}", "~": r"$\sim$", "\u00a0": "~"}
URL_RE = re.compile(r"https://(?:[^\s()<>]|\([^\s()<>]*\))+(?<![.,;:])")  # balanced brackets belong to the link (DOI S0022-2836(86)...)


SUB = {chr(0x2080 + i): str(i) for i in range(10)}
SUP = {"\u00b9": "1", "\u00b2": "2", "\u00b3": "3", **{chr(0x2070 + i): str(i) for i in (0, 4, 5, 6, 7, 8, 9)}}


def esc_char(c: str) -> str:
    if c == "_":
        return r"\_\hspace{0pt}"  # long repository identifiers may break after an underscore
    if c in SPECIAL:
        return SPECIAL[c]
    if c == "\u2032":
        return r"\ensuremath{'}"  # 5-prime / 3-prime
    if c in SUB:
        return rf"\ensuremath{{_{{{SUB[c]}}}}}"
    if c in SUP:
        return rf"\ensuremath{{^{{{SUP[c]}}}}}"
    # Latin Modern Roman has no Greek and lacks some math symbols (<=, >=, x, +-, arrows, set signs): take them
    # from the matching Latin Modern Math font so text and math share one design
    if ord(c) > 127 and (unicodedata.category(c) == "Sm" or 0x370 <= ord(c) <= 0x3FF):
        return rf"\ensuremath{{{c}}}"
    return c


TIE_RE = [(re.compile(p), r) for p, r in (
    (r"\b(Figs?\.|Figure|Tables?|Methods|Note|Pillar|Model|Rep|et) (?=[A-Z]?\d|al\.)", "\\1\u00a0"),
    (r"\b([DC]\.) (?=melanogaster|elegans)", "\\1\u00a0"),
    (r"(?<=\d) (?=(?:bp|kb|Mb|GB|KB|mm|s|min)\b)", "\u00a0"),
    (r"(?<=\S) (?=\[\d+(?:[–,\s\d])*\])", "\u00a0"),
    (r"(?<=[≤≥<>=]) (?=[\d−+])", "\u00a0"))]
CITE_RE = re.compile(r"\[(\d+(?:(?:–|,[ \u00a0])\d+)*)\]")
LINK_CITES = [True]  # off inside the reference list


def esc_plain(s: str) -> str:
    return "".join(esc_char(c) for c in s)


def esc(s: str) -> str:
    """Escape text; tie cross-references, units and citations; link each citation number to its reference."""
    for pat, rep in TIE_RE:
        s = pat.sub(rep, s)
    out, pos = [], 0
    for m in CITE_RE.finditer(s) if LINK_CITES[0] else ():
        out += [esc_plain(s[pos:m.start()]),
                "[" + re.sub(r"\d+", lambda n: rf"\hyperlink{{ref-{n.group(0)}}}{{{n.group(0)}}}", m.group(1)) + "]"]
        pos = m.end()
    return "".join(out) + esc_plain(s[pos:])


DOI_RE = re.compile(r"doi:(10\.\S+[^\s.,;])")


def url_out(u: str) -> str:
    """A clickable URL that may break only after a '/' (each segment is an unbreakable box), so a DOI or link
    never strands a few trailing characters ('14', '.004') on a line of their own (§2.4 item 3)."""
    segs = re.findall(r"[^/]*/+|[^/]+$", u.removeprefix("https://"))
    segs[0] = "https://" + segs[0]
    if len(segs) > 1 and len(segs[-1]) <= 6:  # a short final segment stays with its predecessor
        segs[-2:] = [segs[-2] + segs[-1]]
    if u.startswith("https://doi.org/") and len(segs) > 2:
        segs[:2] = [segs[0] + segs[1]]  # 'https://doi.org/10.xxxx/' is one unit
    boxes = r"\allowbreak ".join(r"\mbox{\nolinkurl{" + x + "}}" for x in segs)
    return r"\href{" + u.replace("%", r"\%").replace("#", r"\#") + "}{" + boxes + "}"


def text_out(s: str) -> str:
    if DOI_RE.search(s):
        parts, pos = [], 0
        for m in DOI_RE.finditer(s):
            parts.append(text_out(s[pos:m.start()]))
            parts.append(url_out("https://doi.org/" + m.group(1)))
            pos = m.end()
        return "".join(parts) + text_out(s[pos:])
    out, pos = [], 0
    for m in URL_RE.finditer(s):
        out.append(esc(s[pos:m.start()]))
        out.append(url_out(m.group(0)))
        pos = m.end()
    out.append(esc(s[pos:]))
    return restore_math("".join(out))


def is_literal_code(c: str) -> bool:
    return bool(re.search(r"[A-Za-z_]/", c) or c.endswith("/") or re.search(r"\.[A-Za-z]{2,4}$", c) or c.startswith("-") or re.fullmatch(r"[0-9a-f]{7,64}", c))


def code_out(c: str) -> str:
    if c.startswith("https://"):
        return url_out(c)
    if is_literal_code(c):
        c = c.replace("{", "").replace("}", "")
        if re.fullmatch(r"[0-9a-f]{7,64}", c):
            return r"\nolinkurl{" + c + "}"  # a hash may break anywhere
        # a path or identifier breaks only after '/' or '_', so '.json' / '.tsv' never wrap alone
        segs = re.findall(r"[^/_]*[/_]+|[^/_]+$", c)
        if len(segs) > 1 and len(segs[-1]) <= 6:
            segs[-2:] = [segs[-2] + segs[-1]]
        return r"\allowbreak ".join(r"\mbox{\nolinkurl{" + x + "}}" for x in segs)
    return text_out(c)  # internal label: body typeface (§2.2 rule 2)


def tie_last_words(children) -> None:
    """Bind the final two words of a title / heading / table caption with a no-break space, so no single word
    is ever left alone on its last line (§2.4 item 3); a final word of >= 12 characters is long enough alone."""
    words = "".join(c.content for c in children if c.type in ("text", "code_inline")).split()
    if len(words) < 3 or len(words[-1]) >= 12:
        return
    for c in reversed(children):
        if c.type == "text" and " " in c.content.rstrip():
            body = c.content.rstrip()
            k = body.rindex(" ")
            c.content = body[:k] + "\u00a0" + body[k + 1:] + c.content[len(body):]
            return


def tie_tail(children, chars: int = 14) -> None:
    """Bind the last words of a paragraph, so its last line holds at least ~``chars`` characters."""
    n = 0
    for c in reversed(children):
        if c.type not in ("text", "code_inline"):
            continue
        tail = ""
        for ch in reversed(c.content):
            if n >= chars:
                return
            if ch == " " and c.type == "text":
                k = len(c.content) - len(tail) - 1
                c.content = c.content[:k] + "\u00a0" + c.content[k + 1:]
            tail += ch
            n += 1


def inline(children, ctx: str = "body") -> str:
    """ctx: body | heading | table | abstract.  Returns LaTeX."""
    out: list[str] = []
    if ctx == "declaration":  # §2.1 closing declaration: model names in plain Roman (§2.2 rule 3)
        children = [t for t in children if t.type not in ("strong_open", "strong_close")]
    bold_ok = ctx in ("heading", "table", "abstract", "refs")
    first = True
    for t in children:
        if t.type == "text":
            out.append(text_out(t.content))
        elif t.type in ("softbreak",):
            out.append(" ")
        elif t.type == "hardbreak":
            out.append(r"\\ ")
        elif t.type == "em_open":
            out.append(r"\emph{")  # nested emphasis toggles back to Roman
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


# ------------------------------------------------------------------------------------------- tables
# Column widths are sized from real Latin Modern Roman glyph advances (scripts/data/lmroman10_widths.json,
# written by scripts/make_font_widths.py), so that wrapping is predicted, not guessed.
GLYPH_W = json.loads((Path(__file__).resolve().parent / "data/lmroman10_widths.json").read_text())
SPACE_EM = 0.3333
SAFETY = 1.015  # allot measured width x 1.5 % + 1 pt per cell (checked against LaTeX's own \settowidth: the
PAD_PT = 1.0    # widest cell of every table falls inside its allotment)


def glyph_em(ch: str, face: str) -> float:
    if ch == "\x06":
        return float(face)
    if face == "mono":
        return 0.525  # Latin Modern Mono: fixed advance
    if ch == "\u00a0":
        return GLYPH_W.get(face, GLYPH_W["regular"]).get(" ", SPACE_EM)
    if ch in "\x01\x02\x03":
        return {"\x01": 0.444, "\x02": 0.556, "\x03": 0.65}[ch]
    return GLYPH_W.get(face, GLYPH_W["regular"]).get(ch, GLYPH_W["regular"].get(ch, 0.55))


MATH_GAP = {"bin": "\x01", "rel": "\x02", "sym": "\x03"}  # pseudo-glyphs: 2 x medium / thick space, a symbol


def math_chars(tex: str) -> list[tuple[str, str]]:
    """Approximate glyph run of an inline formula: letters in italic, the rest upright, TeX's spacing around
    binary operators and relations, and one symbol width per command such as \\lambda."""
    body = tex.strip("$")
    body = re.sub(r"\\(mathrm|text|mathbf|mathit|operatorname)\s*\{([^{}]*)\}", lambda m: "\x04" + m.group(2) + "\x05",
                  body)
    out, upright = [], False
    for m in re.finditer(r"\\[A-Za-z]+|.", body):
        tok = m.group(0)
        if tok in ("\x04", "\x05"):
            upright = tok == "\x04"
        elif tok.startswith("\\"):
            if tok in (r"\times", r"\pm", r"\cdot"):
                out += [("\x03", "x"), (MATH_GAP["bin"], "x")]
            elif tok in (r"\le", r"\leq", r"\ge", r"\geq", r"\approx", r"\sim", r"\to", r"\rightarrow"):
                out += [("\x03", "x"), (MATH_GAP["rel"], "x")]
            elif tok not in (r"\left", r"\right", r"\,", r"\frac", r"\exp", r"\log"):
                out.append(("\x03", "x"))
        elif tok in "{}_^ ":
            continue
        elif tok in "+-−":
            out += [(tok if tok != "-" else "−", "math"), (MATH_GAP["bin"], "x")]
        elif tok in "=<>≤≥":
            out += [(tok, "math" if tok in "≤≥" else "regular"), (MATH_GAP["rel"], "x")]
        else:
            out.append((tok, "regular" if (upright or not tok.isascii() or not tok.isalpha()) else "mathit"))
    # italic corrections and math-axis spacing set a formula ~12 % wider than its bare advances (measured with
    # \settowidth on this preamble): charged as one invisible pseudo-glyph whose width rides in the face slot
    bare = sum(glyph_em(c, f) for c, f in out)
    return out + [("\x06", f"{0.12 * bare:.4f}")]


def cell_words(children, bold: bool) -> list[float]:
    """Widths (em) of the space-separated words of one cell, each glyph measured in its own face."""
    face = ["bold" if bold else "regular"]
    chars: list[tuple[str, str]] = []
    for t in children:
        if t.type == "code_inline" and is_literal_code(t.content):
            chars += [(ch, "mono") for ch in t.content]  # Latin Modern Mono: fixed 0.525 em advance
        elif t.type in ("text", "code_inline"):
            for k, part in enumerate(re.split(r"QMATHI(\d{4})Q", t.content)):
                if k % 2:
                    chars += math_chars(MATH[int(part)])
                else:
                    chars += [(ch, "math" if esc_char(ch).startswith(r"\ensuremath{" + ch) else face[-1])
                              for ch in part]
        elif t.type == "softbreak":
            chars.append((" ", face[-1]))
        elif t.type == "em_open":
            face.append("bolditalic" if face[-1] == "bold" else "italic")
        elif t.type == "strong_open":
            face.append("bold")
        elif t.type in ("em_close", "strong_close"):
            face.pop()
    # a bold cell's word spaces are wider than SPACE_EM: charge the difference to each word
    space_extra = GLYPH_W["bold"][" "] - SPACE_EM if bold else 0.0
    words, cur, prev = [], 0.0, ""
    for ch, f in chars + [(" ", "regular")]:
        if ch == " ":  # (a no-break space U+00A0 is measured inside its word)
            if cur:
                # TeX's extra inter-sentence space after . ? ! : (not after a capital), charged to the word
                words.append(cur + (0.111 if len(prev) == 2 and prev[1] in ".?!:" and not prev[0].isupper()
                                    else 0.0) + space_extra)
            cur, prev = 0.0, ""
        else:
            cur += glyph_em(ch, f)
            prev = (prev + ch)[-2:]
            cur += 0.05 if f == "math" else 0.0  # italic correction / sidebearing of isolated math glyphs
    return words or [0.0]


def n_lines(words: list[float], width: float) -> int:
    """Greedy (ragged) line breaking of measured words into a column of ``width`` (same unit as words)."""
    lines, cur = 1, -1.0
    for w in words:
        need = w if cur < 0 else cur + SPACE_EM + w
        if cur >= 0 and need > width:
            lines, cur = lines + 1, w
        else:
            cur = need
    return lines


def min_width_for(words: list[float], k: int, lo: float, hi: float) -> float:
    """Smallest width (to 0.01 em) at which ``words`` set in at most k lines."""
    if n_lines(words, lo) <= k:
        return lo
    while hi - lo > 0.01:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if n_lines(words, mid) <= k else (mid, hi)
    return hi


BIND_RE = re.compile(r"(^| )([=≤≥<>→×]) (?=\S)")


def bind_relations(rows) -> None:
    """In table cells, tie 'M = 5', 'P ≤ 0.001', '4.88 → 3.55' with non-breaking spaces, so a relation is never
    split across lines (an overrun then moves the whole expression, not just its value)."""
    for r in rows:
        for c in r:
            for t in c:
                if t.type == "text":
                    t.content = BIND_RE.sub(lambda m: (m.group(1) and "\u00a0") + m.group(2) + "\u00a0", t.content)
                    t.content = re.sub(r"\b([DC]\.) (?=melanogaster|elegans)", "\\1\u00a0", t.content)
                    t.content = re.sub(r"(?<=\[)([−+]?[\d.]+), (?=[−+]?[\d.]+\])",
                                       lambda m: m.group(1) + ("," + "\u00a0" if "." in m.group(1) else ", "), t.content)


TABLE_LOG: list[dict] = []  # one entry per rendered table, checked by lint item (vii)
ARRAY_STRETCH = [1.15]  # 0.95 inside the Supplementary Material


def render_table(rows, aligns, landscape: bool) -> str:
    """Render one Markdown table as an unbroken tabular (cell text is restored afterwards: rendering is side-effect free)."""
    saved = [(t, t.content) for r in rows for c in r for t in c]
    try:
        return _render_table(rows, aligns, landscape)
    finally:
        for t, txt in saved:
            t.content = txt


def _render_table(rows, aligns, landscape: bool) -> str:
    ncol = len(aligns)
    width_pt = (249.0 if landscape else 162.0) / 0.3528
    tabsep = 3.0
    header_text = [[t.content for t in c] for c in rows[0]]
    bind_relations(rows)
    cells = [[cell_words(c, bold=(i == 0)) for c in r] for i, r in enumerate(rows)]
    if sum(max(max(ws) for ws in col) for col in zip(*cells)) > (width_pt - 2 * tabsep * (ncol - 1)) / 9.0 / SAFETY \
            - PAD_PT / 9.0 * ncol:  # tied header relations would force type below 9 pt: let the header break
        for c, texts in zip(rows[0], header_text):
            for t, txt in zip(c, texts):
                t.content = txt
        cells[0] = [cell_words(c, bold=True) for c in rows[0]]
    natural = [max(sum(ws) + SPACE_EM * (len(ws) - 1) for ws in col) for col in zip(*cells)]
    floor = [max(max(ws) for ws in col) for col in zip(*cells)]  # no column narrower than its longest word

    def allocate(avail: float) -> list[float]:
        """Column widths (em) minimising table height in lines, then total wrapped cell lines (so a cell that
        would overrun by a few characters is given them whenever another column can spare the width).
        Each column only takes widths at which one of its cells changes line count; greedy widening first,
        then pairwise width transfers between columns until no move improves."""
        cands, prof = [], []
        for j in range(ncol):
            ts = {floor[j]}
            for i in range(len(rows)):
                for k in range(1, n_lines(cells[i][j], floor[j])):
                    ts.add(min_width_for(cells[i][j], k, floor[j], natural[j] + 0.01))
            cands.append(sorted(ts))
            prof.append({t: [n_lines(cells[i][j], t) for i in range(len(rows))] for t in ts})

        def cost(w) -> tuple:
            # header lines past the second count double; each wrapped body row costs one more line, and one
            # more again if it is the row label (first column) that wraps
            per_row = [max(prof[j][w[j]][i] for j in range(ncol)) for i in range(len(rows))]
            head = per_row[0] + max(per_row[0] - 2, 0)
            body = sum(per_row[1:]) + sum(x > 1 for x in per_row[1:]) + sum(prof[0][w[0]][i] > 1
                                                                          for i in range(1, len(rows)))
            return (head + body, sum(sum(prof[j][w[j]]) for j in range(ncol)))

        if sum(floor) > avail:
            return floor[:]

        # 1) row-first: lower one row's line budget at a time, always the row that costs the least extra width
        #    (the header's lines past the second count double), while the widths still fit
        def mw(i, j, k):
            return min_width_for(cells[i][j], k, floor[j], natural[j] + 0.01)

        def widths(h):
            return [max(mw(i, j, h[i]) for i in range(len(rows))) for j in range(ncol)]

        h = [max(n_lines(cells[i][j], floor[j]) for j in range(ncol)) for i in range(len(rows))]
        base = sum(widths(h))
        while True:
            best = None
            for i in range(len(rows)):
                if h[i] == 1:
                    continue
                trial = h[:]
                trial[i] -= 1
                extra = sum(widths(trial))
                if extra > avail + 1e-9:
                    continue
                gain = 2 if (i == 0 and h[0] > 2) else 2 if (i > 0 and h[i] == 2) else 1
                if best is None or (extra - base) / gain < best[0]:
                    best = ((extra - base) / gain, trial, extra)
            if best is None:
                break
            _, h, base = best
        w = widths(h)
        cur = cost(w)
        # 2) polish: single widenings and pairwise width transfers, also cutting needless one-word overruns
        for _ in range(500):
            spare = avail - sum(w)
            best = None
            for j in range(ncol):
                for t in cands[j]:
                    if t <= w[j]:
                        continue
                    need = t - w[j] - spare
                    donors = [None] if need <= 1e-9 else range(ncol)
                    for k in donors:
                        trial = w[:]
                        trial[j] = t
                        if k is not None:
                            if k == j:
                                continue
                            fit = [u for u in cands[k] if u <= w[k] - need + 1e-9]
                            if not fit:
                                continue
                            trial[k] = fit[-1]
                        c = cost(trial)
                        if c < cur and (best is None or c < best[0]):
                            best = (c, trial)
            if best is None:
                break
            cur, w = best
        spare = avail - sum(w)
        short = [max(natural[j] - w[j], 0.0) for j in range(ncol)]
        share = short if sum(short) > 0 else [1.0] * ncol
        return [w[j] + spare * share[j] / sum(share) for j in range(ncol)]

    def height(w) -> int:
        """Header lines (past the second counted double) + body lines + one per wrapped row / row label."""
        lines = [max(n_lines(cells[i][j], w[j]) for j in range(ncol)) for i in range(len(rows))]
        stub = sum(n_lines(cells[i][0], w[0]) > 1 for i in range(1, len(rows)))
        return lines[0] + max(lines[0] - 2, 0) + sum(lines[1:]) + sum(x > 1 for x in lines[1:]) + stub

    # font size: 10 pt (portrait tables of up to five columns) or 9 pt, whichever reads better -- 9 pt only if it
    # makes the table at least 15 % shorter; 8 pt solely as a fallback when some word cannot fit at 9 pt
    chosen = None
    for size, pt in ((r"\small", 10.0), (r"\footnotesize", 9.0), (r"\scriptsize", 8.0)):
        if size == r"\small" and (landscape or ncol >= 6):
            continue
        if size == r"\scriptsize" and chosen is not None:
            break
        avail = (width_pt - 2 * tabsep * (ncol - 1)) / pt / SAFETY - PAD_PT / pt * ncol  # in em of this size
        if sum(floor) > avail:
            continue
        w = allocate(avail)
        if chosen is None or height(w) <= 0.85 * height(chosen[2]):
            chosen = (size, pt, w)
    assert chosen, "table too wide for the page at every permitted size"
    size, pt, w = chosen
    body_lines = [max(n_lines(cells[i][j], w[j]) for j in range(ncol)) for i in range(1, len(rows))]
    ruled = max(body_lines) > 1  # wrapped rows get thin separators so each record reads as one unit

    spec = []
    for j, a in enumerate(aligns):
        frac = (w[j] * pt * SAFETY + PAD_PT + 2 * tabsep) / width_pt
        just = {"right": r"\raggedleft", "center": r"\centering"}.get(a, r"\raggedright")
        spec.append(rf">{{{just}\arraybackslash}}m{{\dimexpr {frac:.4f}\linewidth-2\tabcolsep\relax}}")
    lines = [size, rf"\setlength{{\tabcolsep}}{{{tabsep:g}pt}}\renewcommand{{\arraystretch}}{{{ARRAY_STRETCH[0]:g}}}",
             r"\begin{tabular}{@{}" + "".join(spec) + "@{}}", r"\toprule"]
    head = " & ".join(r"\textbf{" + inline(c, "table") + "}" for c in rows[0]) + r" \\"
    lines += [head, r"\midrule"]
    sep = r"\busyrowsep"  # template macro: thin black!22 0.3-pt rule
    for n, r in enumerate(rows[1:]):
        if ruled and n:
            lines.append(sep)
        cells_tex = [inline(c, "table") for c in r]
        lines.append(" & ".join(cells_tex) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    TABLE_LOG.append(dict(rows=len(rows) - 1, max_body_lines=max(body_lines), seps=sum(x == sep for x in lines),
                          height_pt=sum(body_lines) * pt * 1.15 * 1.2 + (len(rows) - 2) * 1.5 * ruled))
    return "\n".join(lines)


# ------------------------------------------------------------------------------------------- figures
def fig_block(stem: str, label: str) -> str:
    """Full-width figure page as a page-only float: text flows on around it, and main tables stay at a page top."""
    pdf = FIG / f"{stem}.pdf"
    assert pdf.exists(), pdf
    return rf"\fullpagefigurelabelled{{{pdf}}}{{\addcontentsline{{toc}}{{subsection}}{{{label}}}}}"


# ------------------------------------------------------------------------------------------- document
# Canonical template now loads Latin Modern by OpenType filename and omits amssymb natively.

# typesetting-only additions appended after the canonical template (no change to its fonts, margins or links)
PREAMBLE_EXTRA = r"""
\AtBeginDocument{\renewcommand{\mathbf}{\symbfup}\renewcommand{\boldsymbol}{\symbfit}}
\renewcommand{\topfraction}{0.9}\renewcommand{\textfraction}{0.08}\renewcommand{\floatpagefraction}{0.8}
\setlength{\emergencystretch}{4em}\tolerance=1500
\hypersetup{bookmarksnumbered=false,pdfproducer={}}
\pagestyle{plain}
\frenchspacing
\relpenalty=10000 \binoppenalty=10000 % no line break inside an inline formula
\AtBeginDocument{\abovedisplayshortskip=8pt plus 2pt}
\hyphenation{Table Tables Methods Corduroy}
% references: ragged right (no stretched lines beside unbreakable DOIs), slightly tighter
\renewenvironment{preprintrefs}{\begingroup\small\linespread{1.05}\selectfont\interlinepenalty=10000
  \begin{enumerate}[label={[\arabic*]},leftmargin=2.4em,itemsep=2pt,parsep=0pt,topsep=4pt]\raggedright}
  {\end{enumerate}\endgroup}
\renewcommand{\busyrowsep}{\arrayrulecolor{black!22}\specialrule{0.3pt}{1pt}{1pt}\arrayrulecolor{black}}
"""


def preamble(title: str) -> str:
    tpl = TEMPLATE.read_text()
    assert "__TITLE__" in tpl and f"pdfauthor={{{AUTHOR}}}" in tpl
    assert "\\usepackage{lineno}" not in tpl and "\\linenumbers" not in tpl  # no margin line numbers
    assert "lmroman10" in tpl and "latinmodern-math.otf" in tpl and "amsmath,amssymb" not in tpl and r"\usepackage{amssymb}" not in tpl
    # same size as the template's \fullpagefigure, plus a bookmark anchor on the figure page
    gfx = re.search(r"\\includegraphics\[[^\]]*\]\{#1\}", tpl).group(0)
    # no \newgeometry inside a float: the figure is centred on the normal text block and overhangs it evenly
    gfx = gfx.replace(r"height=\textheight", "height=262mm")
    assert "262mm" in gfx
    labelled = (r"\newcommand{\fullpagefigurelabelled}[2]{\begin{figure}[p]\phantomsection#2"
                r"\vbox to\dimexpr\textheight-\topskip\relax{\vss\hbox to\textwidth{\hss" + gfx + r"\hss}\vss}\end{figure}}" + "\n")
    return tpl.replace("__TITLE__", title) + PREAMBLE_EXTRA + labelled + "\\begin{document}\n"


# ------------------------------------------------------------------------------------------- §2.3 lint gate
# whole-paper process-free gate, applied to unprotected() text (prose, headings, tables, Supplementary Note 1).
# "dyad symmetry audit" and the declaration's "read-only code and statistical audits" are science / disclosure and
# pass: only workflow phrases built on "audit" are banned.
FORBIDDEN = [r"vault", r"unseal", r"sha-?256", r"cryptograph", r"single[- ]shot", r"single-pass", r"pre-?regist",
             r"hill-?climb", r"goodhart", r"sandbag", r"VAL_?DEV", r"\bDEV\b", r"post-audit", r"adversarial audit",
             r"\bAUDIT [123]\b", r"audit (pass|steer)", r"\bsteers?\b", r"falsification gate", r"retir.*hypothesis",
             r"Extended Data Note", r"process_governance", r"edfig1_governance", r"Repository Process Diagram",
             r"validation holdout", r"locked test", r"\baudit\w*"]
DECLARED_AUDIT = "independent read-only code and statistical audits"  # the closing declaration's only use of the word
MODELS = ("Gemini Neon", "Claude Fable 5.2", "Claude Opus 5.5")
GENERIC_MODELS = r"Google Gemini models?|Anthropic Claude models?|Claude (Fable|Opus)(?! \d)"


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
    if not re.search(r"(?m)^\d{4}-\d{2}-\d{2}$", head):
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
    if raw.count(DECLARED_AUDIT) != 1:
        errs.append("(iv) AI declaration wording changed")
    plain = unprotected(raw.replace(DECLARED_AUDIT, " " * len(DECLARED_AUDIT)))
    for n, ln in enumerate(plain.splitlines(), 1):
        for pat in FORBIDDEN:
            for m in re.finditer(pat, ln, 0 if "DEV" in pat or "AUDIT" in pat else re.I):
                errs.append(f"(iii) process token '{m.group(0)}', draft line {n}: ...{ln[max(0, m.start() - 40):m.end() + 30]}...")
    avail = section(raw, AVAIL, "\n" + REFS)
    if "*AI-assisted development and author responsibility.*" not in avail:
        errs.append("(iv) closing AI declaration missing from Code and Data Availability")
    errs += [f"(iv) AI declaration must name {m}" for m in MODELS if m not in avail]
    for m in re.finditer(GENERIC_MODELS, raw):
        errs.append(f"(iv) generic or unversioned model name: {m.group(0)}")
    body = section(raw, "## Abstract", "\n" + AVAIL) + raw[raw.index("\n" + SUPP):]
    body = re.sub(r"```.*?```", "", body, flags=re.S)
    prose = [ln for ln in body.splitlines() if ln.strip() and not ln.startswith(("|", "#"))]
    for ln in prose:
        if "`" in ln:
            errs.append(f"(v) inline backtick in body prose: {ln[:90]}")
        txt = re.sub(r"^\*\*(Motivation|Results|Conclusion):\*\*|^\*\*Table \d+ \| [^*]+\*\*$", "", ln)
        if "**" in txt:
            errs.append(f"(vi) bold inside a body paragraph: {ln[:90]}")
    if re.search(r"^#+\s*Figure (Captions|Legends)", raw, re.M | re.I):
        errs.append("(vii) duplicate Figure Captions / Legends section")
    order = ["## Abstract", "## 1. Introduction", "## 2. Results", "## 3. Discussion", "## 4. Methods",
             AVAIL, REFS, SUPP]
    pos = [raw.find(h + "\n") for h in order]
    if -1 in pos or pos != sorted(pos):
        errs.append(f"(order) section order must be {order}")
    return errs + lint_24(raw)


US_SPELLINGS = re.compile(
    r"\b(tumors?|colors?|colored|analyz\w*|modeling|modeled|localiz\w*|artifacts?|favor(s|ed|ing)?|"
    r"neighbor\w*|generaliz\w*|regulariz\w*|characteriz\w*|standardiz\w*|normaliz\w*|centered|centering|"
    r"deproteiniz\w*|stabiliz\w*|catalog|visualiz\w*|minimiz\w*|maximiz\w*|optimiz\w*|summariz\w*|"
    r"behavior\w*|labeled|labeling|leukemi\w*|gray)\b", re.I)
PROTECT_RE = re.compile(r"```.*?```|!\[[^\]\n]*\]\([^)\n]*\)|\$\$.*?\$\$|`[^`\n]*`|\$[^$\n]*\$|https?://\S+", re.S)
MPL_STRINGS = re.compile(r"^(center|center left|center right|upper center|lower center|center_baseline|"
                         r"[\w.]*color|gray|grey)$")  # option values and rcParams keys, not drawn text


def unprotected(text: str) -> str:
    """Prose with code spans/blocks, inline and display math and URLs blanked out."""
    return PROTECT_RE.sub(lambda m: " " * len(m.group(0)) if "\n" not in m.group(0) else "\n" * m.group(0).count("\n"),
                          text)


def figure_text_strings(path: Path) -> list[tuple[int, str]]:
    """String literals of a plotting script (the text it can draw), minus bare matplotlib option values."""
    import io
    import tokenize
    out = []
    for tok in tokenize.generate_tokens(io.StringIO(path.read_text()).readline):
        if tok.type == tokenize.STRING or tok.type == getattr(tokenize, "FSTRING_MIDDLE", -1):
            body = re.sub(r"^[rbfuRBFU]*(\"\"\"|'\'\'|\"|')|(\"\"\"|'\'\'|\"|')$", "", tok.string)
            if not MPL_STRINGS.match(body.strip()):
                out.append((tok.start[0], body))
    return out


def lint_24(raw: str) -> list[str]:
    """§2.4 item 8 pre-typeset assertions (i)-(viii); (vii) is asserted on the rendered tables after the build."""
    errs = []
    refs = section(raw, REFS, "\n" + SUPP)
    avail = section(raw, AVAIL, "\n" + REFS)
    if "https://github.com/ojr-projects/weft-phase" not in avail:
        errs.append("(i) Code and Data Availability lacks https://github.com/ojr-projects/weft-phase")
    nonref = raw.replace(refs, "\n" * refs.count("\n"))
    prose = unprotected(nonref)
    for ln_no, ln in enumerate(prose.splitlines(), 1):
        if re.search(r"(?<![\w.])\d+(\.\d+)?e[-+]?\d+\b", ln):
            errs.append(f"(ii) computer e-notation, line {ln_no}: {ln.strip()[:80]}")
        if "_" in ln:
            errs.append(f"(iii) raw underscore outside code/math/URL, line {ln_no}: {ln.strip()[:80]}")
        for m in US_SPELLINGS.finditer(ln):
            errs.append(f"(viii) US spelling '{m.group(0)}', draft line {ln_no}")
    # (iv) tables: headings numbered 1..k in order, and first citations in the same order
    HEAD = {"Table": r"(?m)^\*\*Table ", "Supplementary Table": r"(?m)^### Supplementary Table S"}
    for prefix, pat in (("Table", r"(?<!Supplementary )Table (\d+)\b"), ("Supplementary Table", r"Supplementary Tables? S(\d+)\b")):
        heads = [int(x) for x in re.findall(HEAD[prefix] + r"(\d+) \| ", raw)]
        if heads != list(range(1, len(heads) + 1)):
            errs.append(f"(iv) {prefix} headings out of order: {heads}")
        need = N_TABLES if prefix == "Table" else N_SUPP_TABLES
        if len(heads) != need:
            errs.append(f"(iv) expected {need} {prefix}s, found {len(heads)}")
        first = []
        for m in re.finditer(pat, re.sub(HEAD[prefix] + r".*$", "", raw)):
            if int(m.group(1)) not in first:
                first.append(int(m.group(1)))
        if first != sorted(first):
            errs.append(f"(iv) {prefix}s first cited out of order: {first}")
        for h in re.findall(HEAD[prefix] + r"\d+ \| (.*)$", raw):
            if not h.rstrip("*").endswith("."):
                errs.append(f"(iv) {prefix} title lacks its trailing period: {h[:60]}")
    if not re.search(r"(?m)^### Supplementary Note 1 \| \S", raw):
        errs.append("(order) need a 'Supplementary Note 1 | Title' heading for the corrections cited in the text")
    cited = {int(x) for x in re.findall(r"Figs?\. (\d+)", raw)}
    marked = re.findall(r"(?m)^!\[Figure (\d+)\]\(\.\./figures/(\w+)\.png\)$", raw)
    if cited != set(MAIN_FIGS) or {int(n): stem for n, stem in marked} != MAIN_FIGS or len(marked) != len(MAIN_FIGS):
        errs.append(f"(order) figures cited {sorted(cited)} / marked {marked} do not match the figures built")
    tpl = TEMPLATE.read_text()
    if not re.search(r"(?m)^\\renewcommand\{\\tabularxcolumn\}\[1\]\{m\{#1\}\}", tpl):
        errs.append("(v) template lacks \\renewcommand{\\tabularxcolumn}[1]{m{#1}}")
    entries = re.findall(r"(?m)^(\[\d+\] .*)$", refs)
    for k, e in enumerate(entries, 1):
        if not e.startswith(f"[{k}] "):
            errs.append(f"(vi) reference {k} must open with [{k}]: {e[:50]}")
        if "https://doi.org/10." not in e or "doi:" in e:
            errs.append(f"(vi) reference {k} needs an https://doi.org/ link: {e[:50]}")
        if not re.search(r"\*[^*]+\* \*\*[^*]+\*\*", e):
            errs.append(f"(vi) reference {k} needs '*Journal* **vol**': {e[:50]}")
    seen: list[int] = []
    for m in CITE_RE.finditer(nonref):
        for part in m.group(1).split(", "):
            a, _, b = part.partition("–")
            seen += [n for n in range(int(a), int(b or a) + 1) if n not in seen]
    if not entries or seen != list(range(1, len(entries) + 1)):
        errs.append(f"(vi) {len(entries)} references, but first citations run {seen}")
    for f in sorted((REPO / "scripts").glob("plot_*.py")) + [REPO / "scripts" / "figstyle_phase.py"]:
        for line, txt in figure_text_strings(f):
            for m in US_SPELLINGS.finditer(txt):
                errs.append(f"(viii) US spelling '{m.group(0)}' in figure text {f.name}:{line}")
    return errs


def wants_landscape(b: dict) -> bool:
    """Rotate wide tables (>= LANDSCAPE_MIN_COLS columns), and long portrait tables whose rows wrap so much that a
    rotated page sets them in under 60 % of the height (keeps a dense table on one page, no 1-2-row tail page)."""
    if b["ncol"] >= LANDSCAPE_MIN_COLS:
        return True
    n = len(TABLE_LOG)
    render_table(b["rows"], b["aligns"], False)
    render_table(b["rows"], b["aligns"], True)
    port, land = TABLE_LOG[n]["height_pt"], TABLE_LOG[n + 1]["height_pt"]
    del TABLE_LOG[n:]
    return port > 0.55 * 249 / 0.3528 and land < 0.6 * port


def build_tex() -> str:
    raw = SRC.read_text()
    errs = lint(raw)
    if errs:
        sys.stderr.write("\n".join("lint: " + e for e in errs) + "\n")
        raise SystemExit(f"§2.3/§2.4 pre-typeset lint gate failed ({len(errs)} issue(s))")
    print("lint: §2.3/§2.4 gate passed (author/date, abstract, whole-paper process tokens, AI model versions, backticks, "
          "bold, captions, section order, GitHub URL, e-notation, underscores, table order and titles, figure "
          "citations, [n] references, British spelling in draft and figure text)")
    TABLE_LOG.clear()
    ARRAY_STRETCH[0] = 1.15
    md = MarkdownIt("commonmark", {"typographer": True}).enable(["table", "smartquotes"])
    toks = md.parse(protect_math(raw))

    blocks: list[dict] = []  # each: {kind, tex, ...}
    i = 0
    in_refs = False
    n_ref = 0
    LINK_CITES[0] = True
    while i < len(toks):
        t = toks[i]
        if t.type == "heading_open":
            lvl = int(t.tag[1])
            inl = toks[i + 1]
            tie_last_words(inl.children)
            txt = inline(inl.children, "heading")
            plain = "".join(c.content for c in inl.children)
            if in_refs and n_ref:
                blocks.append(dict(kind="raw", tex=r"\end{preprintrefs}"))
            in_refs = plain.strip() == "References"
            LINK_CITES[0] = not in_refs
            # bookmark text: math reduced to its characters
            mark = re.sub(r"QMATHI(\d{4})Q", lambda m: MATH[int(m.group(1))], plain)
            blocks.append(dict(kind="heading", level=lvl, tex=txt, plain=esc_plain(mark), source=plain))
            i += 3
            continue
        if t.type == "paragraph_open":
            inl = toks[i + 1]
            content = inl.content.strip()
            kids = inl.children
            if re.fullmatch(r"QMATHD\d{4}Q", content):
                # same TeX paragraph as its lead-in sentence, so a page break cannot separate the two
                blocks[-1]["tex"] += "\n" + r"\[" + tex_math(MATH[int(content[6:10])]) + r"\]"
            elif kids[0].type == "image":
                pass  # figure marker, checked by the lint; the figure is placed after its first citation
            elif in_refs:
                n_ref += 1
                assert kids[0].type == "text" and kids[0].content.startswith(f"[{n_ref}] "), content[:60]
                kids[0].content = kids[0].content[len(f"[{n_ref}] "):]  # the environment prints [n]
                begin = r"\begin{preprintrefs}" if n_ref == 1 else ""
                blocks.append(dict(kind="raw", tex=begin + rf"\item\hypertarget{{ref-{n_ref}}}{{}}" + inline(kids, "refs")))
            elif re.match(r"\*\*Table \d+ \| ", content):
                tie_last_words(kids)
                blocks.append(dict(kind="caption", tex=inline(kids, "table"), plain=content))
            elif content.startswith("*Note: "):  # table note: Roman, only its label in italic
                assert kids[0].type == "em_open" and kids[-1].type == "em_close" and kids[1].content.startswith("Note: ")
                kids = kids[1:-1]
                kids[0].content = kids[0].content[len("Note: "):]
                blocks.append(dict(kind="note", tex=r"{\small\emph{Note:} " + inline(kids) + r"\par}", plain=content))
            else:
                ctx = "abstract" if re.match(r"\*\*(Motivation|Results|Conclusion):\*\*", content) else "body"
                if content.startswith("*AI-assisted development"):
                    ctx = "declaration"
                tie_tail(kids)
                blocks.append(dict(kind="para", tex=inline(kids, ctx), plain=content))
            i += 3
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

    # ---- group each table with its title (caption paragraph or heading) and its note
    seq: list[dict] = []
    for b in blocks:
        if b["kind"] == "table":
            title_block = seq.pop()
            assert title_block["kind"] in ("caption", "heading"), "a table must directly follow its title"
            seq.append(dict(b, title=title_block, note=None))
        elif b["kind"] == "note":
            assert seq[-1]["kind"] == "table" and seq[-1]["note"] is None, "a note must directly follow its table"
            seq[-1]["note"] = b
        else:
            seq.append(b)
    assert not any(b["kind"] == "caption" for b in seq)

    def heading_tex(b) -> str:
        cmd = {2: "section", 3: "subsection", 4: "subsubsection"}[b["level"]]
        return rf"\{cmd}*{{{b['tex']}}}\phantomsection\addcontentsline{{toc}}{{{cmd}}}{{{b['plain']}}}"

    def table_tex(b) -> str:
        gap = r"\par\vspace{4pt}"
        note = gap + b["note"]["tex"] if b["note"] else ""
        if b["title"]["kind"] == "caption":  # main table: a float, so the text page before it is not cut short
            return "\n".join([r"\begin{table}[!t]", r"{\small\raggedright\hyphenpenalty=10000 " + b["title"]["tex"]
                              + r"\par}\vspace{4pt}{", render_table(b["rows"], b["aligns"], False), "}" + note,
                              r"\end{table}"])
        # supplementary table: title, table and note form one unbreakable box
        land = wants_landscape(b)
        box = "\n".join([r"\par\noindent\begin{minipage}{\linewidth}\setlength{\parskip}{4pt}", heading_tex(b["title"]),
                         "{" + render_table(b["rows"], b["aligns"], land), "}" + note,
                         r"\end{minipage}\par\vspace{16pt plus 8pt}"])
        return r"\begin{landscape}" + box + r"\end{landscape}" if land else box

    out: list[str] = []
    assert seq[0]["kind"] == "heading" and seq[0]["level"] == 1 and seq[1]["plain"] == AUTHOR, "title, author, date first"
    title, stamp = seq[0], date.fromisoformat(seq[2]["plain"])
    out.append(r"\preprinttitleblock{" + title["tex"] + "}{" + f"{stamp.day} {stamp:%B %Y}" + "}")
    placed: set[int] = set()
    cited: set[int] = set()
    in_results = small_open = False
    for b in seq[3:]:
        if b["kind"] == "heading" and b["level"] == 2:
            in_results = b["source"].startswith("2. Results")
            if b["source"] == "Supplementary Material":
                ARRAY_STRETCH[0] = 0.95
                out.append(r"\begingroup\small")  # follows the references directly: no short reference tail page
                small_open = True
        if b["kind"] == "table":
            out.append(table_tex(b))
            continue
        out.append(heading_tex(b) if b["kind"] == "heading" else b["tex"])
        if b["kind"] == "para" and in_results:
            # each figure after its first citation, but never ahead of a lower-numbered figure
            cited.update(int(n) for n in re.findall(r"Figs?\.\s(\d+)", b["plain"]))
            for n, stem in MAIN_FIGS.items():
                if n in placed:
                    continue
                if n not in cited:
                    break
                out.append(fig_block(stem, f"Figure {n}"))
                placed.add(n)
    assert small_open
    out.append(r"\endgroup")
    assert placed == set(MAIN_FIGS), f"main figures never cited in Results: {set(MAIN_FIGS) - placed}"
    body = "\n\n".join(out)
    tex = preamble(title["plain"]) + body + "\n\\end{document}\n"
    assert "QMATH" not in tex, "unrestored math placeholder"
    assert "process_governance" not in tex and "edfig1_governance" not in tex, "process diagram is repository-only"
    # §2.4 lint (v): vertically centred body columns only
    specs = re.findall(r"\\begin\{tabular\}\{(.*)\}", tex)
    assert len(specs) == len(TABLE_LOG) and not any(re.search(r"(?<![a-z])p\{", x) for x in specs) \
        and all("m{" in x for x in specs), "(v) table columns must be m{...}"
    # §2.4 lint (vii): every table whose body wraps carries \busyrowsep between all body rows; no other does
    for t in TABLE_LOG:
        want = t["rows"] - 1 if t["max_body_lines"] > 1 else 0
        assert t["seps"] == want, f"(vii) busy-table rules: {t} (expected {want} separators)"
    print(f"lint: §2.4 (vii) busy-table rules verified on {len(TABLE_LOG)} tables "
          f"({sum(t['seps'] > 0 for t in TABLE_LOG)} ruled)")
    return tex


def find_tectonic() -> str:
    for c in (os.environ.get("TECTONIC"), shutil.which("tectonic"), str(Path.home() / ".local/bin/tectonic")):
        if c and Path(c).exists():
            return c
    raise SystemExit("tectonic not found (set TECTONIC=/path/to/tectonic)")


def lint_pdf(pdf: Path) -> None:
    """Checks on the compiled PDF itself, so text baked into the embedded figures is covered too."""
    def run(*cmd: str) -> str:
        return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    info, text = run("pdfinfo", str(pdf)), run("pdftotext", "-layout", str(pdf), "-")
    flat = re.sub(r"\s+", " ", re.sub(r"(?<=[a-z])-\n\s*(?=[a-z])", "", run("pdftotext", str(pdf), "-")))
    errs = [] if re.search(rf"(?m)^Author:\s+{re.escape(AUTHOR)}$", info) else ["PDF author metadata missing"]
    prose = flat.replace(DECLARED_AUDIT, "")
    for pat in FORBIDDEN + [r"placeholder", r"\bQMATH", r"(?<![\w.])\d+(\.\d+)?e[-+]\d+\b"]:
        for m in re.finditer(pat, prose, 0 if "DEV" in pat or "AUDIT" in pat else re.I):
            errs.append(f"'{m.group(0)}' in the PDF: ...{prose[max(0, m.start() - 50):m.end() + 40]}...")
    a = flat.rindex("Code and Data Availability")
    outside = flat[:a] + flat[flat.index("References", a):]
    errs += [f"raw underscore in the PDF: ...{outside[max(0, m.start() - 40):m.end() + 30]}..."
             for m in re.finditer("_", re.sub(r"https://\S+", "", outside))]
    for n in MAIN_FIGS:
        if (k := flat.count(f"Fig. {n} | ")) != 1:
            errs.append(f"legend title of Fig. {n} appears {k} times")
    errs += [f"{x} missing from the PDF" for x in MODELS if x not in flat]
    if errs:
        raise SystemExit("output lint failed:\n" + "\n".join(errs))
    print(f"lint: compiled PDF passed ({re.search(r'Pages:\s+(\d+)', info).group(1)} pages, {len(text.split())} words)")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--keep-tex", action="store_true", help="also write manuscript/corduroy_manuscript.tex")
    a = ap.parse_args()
    env = dict(os.environ, SOURCE_DATE_EPOCH="1797292800", TZ="UTC")  # fixed timestamp -> reproducible PDF

    def compile_once(td: str, tex: str) -> str:
        p = Path(td) / "corduroy_manuscript.tex"
        p.write_text(tex)
        r = subprocess.run([find_tectonic(), "-X", "compile", "-Z", "deterministic-mode", "--keep-logs",
                            "--keep-intermediates", p.name], cwd=td, capture_output=True, text=True, env=env)
        if r.returncode != 0:
            sys.stderr.write((r.stdout + r.stderr)[-6000:])
            raise SystemExit("tectonic failed")
        return (Path(td) / "corduroy_manuscript.log").read_text(errors="replace")

    with tempfile.TemporaryDirectory() as td:
        tex = build_tex()
        log = compile_once(td, tex)
        if a.keep_tex:
            OUT.with_suffix(".tex").write_text(tex)
        bad = [ln for ln in log.splitlines() if "Missing character" in ln or "Overfull \\" in ln]
        missing = [ln for ln in bad if "Missing character" in ln]
        if missing:
            sys.stderr.write("\n".join(sorted(set(missing))[:20]) + "\n")
            raise SystemExit("missing glyphs in the chosen fonts")
        if any("Overfull \\vbox" in ln for ln in bad):
            raise SystemExit("a figure or table box is taller than its page:\n" + "\n".join(bad))
        for ln in sorted(set(bad))[:40]:
            print("warn:", ln.strip())
        lint_pdf(Path(td) / "corduroy_manuscript.pdf")
        shutil.copyfile(Path(td) / "corduroy_manuscript.pdf", OUT)
    print(f"wrote {OUT.relative_to(REPO)} ({OUT.stat().st_size / 1e6:.2f} MB)")


if __name__ == "__main__":
    main()
