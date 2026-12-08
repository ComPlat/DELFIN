#!/usr/bin/env python3
"""sd_notation_export.py -- the full notation table as Supplementary Data (CSV).

    python3 tools/sd_notation_export.py            # write data/supplementary/SD_notation.csv
    python3 tools/sd_notation_export.py --check    # exit 1 if the file on disk is out of date

Source: si_notation.tex (the complete notation table, printed in the SI at 7 pt; the
same table as CSV).  One row per symbol: group, the symbol as LaTeX,
its meaning (plain text, mathematics kept as LaTeX between $...$ in the *_tex columns), and where it
is defined, both as printed (equation and note numbers from manuscript.aux of the last build) and
as LaTeX labels.  Uses the LaTeX-to-text conversion of tools/impl_map_export.py.  No time stamp.
"""
from __future__ import annotations

import argparse
import csv
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import impl_map_export as imx  # noqa: E402

SRC = os.path.join(PAPER, "si_notation.tex")
OUT = os.path.join(PAPER, "data", "supplementary", "SD_notation.csv")


def notation_rows():
    tex = imx.imx_strip_comments(imx.imx_read(SRC))
    m = re.search(r"\\begin\{longtable\}.*?\\end\{longtable\}", tex, re.S)
    body = m.group(0)
    body = body[body.index("\\endfoot") + len("\\endfoot"):body.rindex("\\end{longtable}")]
    cv = imx.ImxTexToText(imx.imx_aux_labels(), imx.imx_registry_numbers(), imx.imx_link_tables(), {})
    group, out = "", []
    for seg in re.split(r"\\\\\*?", body):
        seg = seg.replace("\\midrule", " ").strip()
        if not seg:
            continue
        mg = re.match(r"\\multicolumn\{3\}\{@\{\}l\}\{(.*)\}\s*$", seg, re.S)
        if mg:
            group = cv.conv(mg.group(1), False).strip()
            continue
        cells = [c.strip() for c in re.split(r"(?<!\\)&", seg)]
        if len(cells) != 3:
            raise SystemExit(f"sd_notation_export: row with {len(cells)} cells: {seg[:80]}")
        sym, meaning, defined = cells
        out.append([group, sym, cv.conv(meaning, False).strip(), meaning,
                    cv.conv(defined, False).strip(), defined])
    return out


def sd_notation_csv():
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["group", "symbol_tex", "meaning", "meaning_tex", "defined", "defined_tex"])
    rows = notation_rows()
    w.writerows(rows)
    return buf.getvalue(), len(rows)


def sdn_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    text, n = sd_notation_csv()
    if a.check:
        ok = os.path.exists(OUT) and imx.imx_read(OUT) == text
        print(f"sd_notation_export: {'up to date' if ok else 'OUT OF DATE (run make sd-map)'} ({n} symbols)")
        return 0 if ok else 1
    with open(OUT, "w", encoding="utf-8") as fh:
        fh.write(text)
    print(f"sd_notation_export: {n} symbols -> {os.path.relpath(OUT, PAPER)}")
    return 0


if __name__ == "__main__":
    sys.exit(sdn_main())
