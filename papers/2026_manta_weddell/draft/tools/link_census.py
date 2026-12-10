#!/usr/bin/env python3
"""link_census.py -- count every link of the printed paper, per type, and guard against losing any.

    python3 tools/link_census.py                    # counts in the working tree (printed .tex files)
    python3 tools/link_census.py --ref 1a02179      # counts at a git commit
    python3 tools/link_census.py --pdf manuscript.pdf   # + link annotations of the PDF (needs PyMuPDF)
    python3 tools/link_census.py --check            # exit 1 if any count is below data/link_count_floor.txt
    python3 tools/link_census.py --write-floor      # record the current counts as the floor

Why: on 26.11.2026 an SI cut moved the Implementation map out of the PDF and its 1023 code links with it.
The links of the paper (code links to the repository, URLs, citations, cross-references to notes, tables,
figures, sections and equations) must never be lost by a cut: a passage may move, its links move with it.
make check-numbers runs --check, so the build fails as soon as any count drops below the recorded floor.
Raise the floor (--write-floor) only when links were added; never lower it without the author's decision.

Printed files: manuscript.tex, figures_main.tex, the figure captions, si_main.tex and every note it inputs
(with si_registration.tex and si_judge_checks.tex, input by si_competitors.tex). LaTeX comments do not count.
Macros with several targets count once per target (\\SIrefs 2, \\SIrefthree 3, \\cite{a,b} 2).
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
FLOOR = os.path.join(PAPER, "data", "link_count_floor.txt")
FIXED = ["manuscript.tex", "figures_main.tex", "figures/captions.tex", "figures/captions_polish.tex", "si_main.tex",
         "si_registration.tex", "si_judge_checks.tex"]

# type -> regex; the value of a match is the number of link targets it carries
TYPES = [
    ("code: RepoFile", r"\\RepoFile\{"),
    ("code: RepoSym", r"\\RepoSym\{"),
    ("code: RepoCommitRef", r"\\(?:RepoCommitRef|WeddellCommitRef)\{"),
    ("url: href", r"\\href\{"),
    ("url: url", r"\\url\{"),
    ("url: doi", r"\\doi\{"),
    ("cite (keys)", r"\\cite[a-zA-Z]*\*?(?:\[[^\]]*\])*\{([^}]*)\}"),
    ("ref: SIref family (targets)", r"\\SIref(?:s|three|range)?\{"),
    ("ref: SItabref", r"\\SItabref\{"),
    ("ref: SIfigref", r"\\SIfigref\{"),
    ("ref: Noteref", r"\\Noteref\{"),
    ("ref: Tabref", r"\\Tabref\{"),
    ("ref: Figref", r"\\Figref\{"),
    ("ref: Secref", r"\\Secref\{"),
    ("ref: Eqref", r"\\Eqref\{"),
    ("ref: eqref / ImplEq", r"\\(?:eqref|ImplEq)\{"),
    ("ref: ref", r"\\ref\*?\{"),
    ("ref: hyperref", r"\\hyperref\["),
]


def lc_strip(tex):
    return "\n".join(re.split(r"(?<!\\)%", line, maxsplit=1)[0] for line in tex.split("\n"))


def lc_read(path, ref):
    if ref:
        r = subprocess.run(["git", "show", f"{ref}:{path}"], cwd=PAPER, capture_output=True, text=True)
        return r.stdout if r.returncode == 0 else None
    p = os.path.join(PAPER, path)
    return open(p, encoding="utf-8").read() if os.path.exists(p) else None


def lc_printed_files(ref):
    files = list(FIXED)
    main = lc_read("si_main.tex", ref) or ""
    for m in re.finditer(r"\\(?:input|SIinputtheory)\{([^}]+)\}", lc_strip(main)):
        f = m.group(1)
        f = f if f.endswith(".tex") else f + ".tex"
        if f not in files and f != "si_setup.tex":
            files.append(f)
    return files


def lc_count_tex(ref=None):
    counts = {name: 0 for name, _ in TYPES}
    per_file = {}
    for f in lc_printed_files(ref):
        tex = lc_read(f, ref)
        if tex is None:
            continue
        t = lc_strip(tex)
        fc = {}
        for name, rx in TYPES:
            if name.startswith("cite"):
                n = sum(len([k for k in m.group(1).split(",") if k.strip()]) for m in re.finditer(rx, t))
            elif name.startswith("ref: SIref family"):
                n = (len(re.findall(r"\\SIref\{", t)) + 2 * len(re.findall(r"\\SIrefs\{", t))
                     + 3 * len(re.findall(r"\\SIrefthree\{", t)) + 2 * len(re.findall(r"\\SIrefrange\{", t)))
            else:
                n = len(re.findall(rx, t))
            counts[name] += n
            fc[name] = n
        per_file[f] = fc
    return counts, per_file


def lc_count_pdf(path):
    import fitz  # PyMuPDF
    uri = internal = 0
    with fitz.open(path) as doc:
        for page in doc:
            for ln in page.get_links():
                if ln.get("kind") == fitz.LINK_URI:
                    uri += 1
                elif ln.get("kind") in (fitz.LINK_GOTO, fitz.LINK_NAMED, fitz.LINK_GOTOR):
                    internal += 1
    return {"pdf: URI links": uri, "pdf: internal links": internal}


def lc_read_floor():
    out = {}
    if os.path.exists(FLOOR):
        for line in open(FLOOR, encoding="utf-8"):
            if line.strip() and not line.startswith("#"):
                k, v = line.rsplit("\t", 1)
                out[k] = int(v)
    return out


def lc_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref")
    ap.add_argument("--pdf")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write-floor", action="store_true")
    ap.add_argument("--per-file", action="store_true")
    ap.add_argument("--list-uris", metavar="PDF", help="print every URI link of a PDF with its page, then stop")
    a = ap.parse_args(argv)
    if a.list_uris:
        import fitz
        with fitz.open(a.list_uris) as doc:
            for page in doc:
                for ln in page.get_links():
                    if ln.get("kind") == fitz.LINK_URI:
                        print(f"{page.number + 1}\t{ln.get('uri')}")
        return 0
    counts, per_file = lc_count_tex(a.ref)
    if a.pdf:
        counts.update(lc_count_pdf(a.pdf))
    if a.write_floor:
        with open(FLOOR, "w", encoding="utf-8") as fh:
            fh.write("# data/link_count_floor.txt -- minimum number of links per type in the printed paper\n"
                     "# (tools/link_census.py; make check-numbers fails below it). Raise only; never lower without\n"
                     "# the author's decision. Tab-separated: type, count.\n")
            for k, v in counts.items():
                if not k.startswith("pdf:"):
                    fh.write(f"{k}\t{v}\n")
        print(f"link_census: floor written ({sum(v for k, v in counts.items() if not k.startswith('pdf:'))} links)")
        return 0
    if a.per_file:
        for f, fc in per_file.items():
            print(f"{f:40s} " + " ".join(f"{v:4d}" for v in fc.values()))
    floor = lc_read_floor()
    bad = []
    for k, v in counts.items():
        fl = floor.get(k)
        mark = "" if fl is None else ("  BELOW FLOOR %d" % fl if v < fl else "")
        if mark:
            bad.append(k)
        if not a.check or mark:
            print(f"{k:32s} {v:6d}{mark}")
    if a.check:
        if bad:
            print("link_census: FAIL -- links lost against data/link_count_floor.txt: " + ", ".join(bad))
            return 1
        print(f"link_census: ok ({sum(v for k, v in counts.items() if not k.startswith('pdf:'))} links, "
              f"none below the floor)")
    return 0


if __name__ == "__main__":
    sys.exit(lc_main())
