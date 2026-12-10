"""Write scripts/data/lmroman10_widths.json: per-character advance widths (in em) of the Latin Modern Roman 10
faces used by the manuscript build, for every character in manuscript/draft.md plus printable ASCII.

The PDF build (system python3, no fontTools) reads this table to size table columns from real glyph widths.
Regenerate after the draft gains new characters:  ../comsequent/.venv/bin/python scripts/make_font_widths.py
"""
import json
from pathlib import Path

from fontTools.ttLib import TTFont

REPO = Path(__file__).resolve().parents[1]
BUNDLE = next((Path.home() / ".cache/tectonic/bundles/data").glob("*/lmroman10-regular.otf")).parent
chars = sorted(set((REPO / "manuscript/draft.md").read_text()) | {chr(c) for c in range(32, 127)} - {"\n"})
out = {}
for face in ("regular", "italic", "bold", "bolditalic"):
    f = TTFont(BUNDLE / f"lmroman10-{face}.otf")
    upem, cmap, hmtx = f["head"].unitsPerEm, f.getBestCmap(), f["hmtx"]
    out[face] = {c: round(hmtx[cmap[ord(c)]][0] / upem, 4) for c in chars if ord(c) in cmap}
# characters the build routes through \ensuremath (Greek, math symbols): advances from Latin Modern Math
f = TTFont(BUNDLE / "latinmodern-math.otf")
upem, cmap, hmtx = f["head"].unitsPerEm, f.getBestCmap(), f["hmtx"]
out["math"] = {c: round(hmtx[cmap[ord(c)]][0] / upem, 4) for c in chars if ord(c) > 127 and ord(c) in cmap}
# letters inside $...$ are set from the Mathematical Italic block (U+1D434..; italic h is U+210E)
def math_italic(c):
    if c == "h":
        return 0x210E
    return 0x1D434 + (ord(c) - 65 if c.isupper() else 26 + ord(c) - 97)
out["mathit"] = {c: round(hmtx[cmap[math_italic(c)]][0] / upem, 4)
                 for c in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz" if math_italic(c) in cmap}
dst = REPO / "scripts/data/lmroman10_widths.json"
dst.write_text(json.dumps(out, ensure_ascii=False, sort_keys=True, indent=0) + "\n")
print(dst, {k: len(v) for k, v in out.items()})
