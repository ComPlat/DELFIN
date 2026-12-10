"""List every \\PN key used in the draft's .tex files with its value in two numbers.tex versions.

Usage: python pn_diff.py DRAFT_DIR OLD_numbers.tex [--changed] [--files a.tex,b.tex]
Prints file:line, key, old value, new value (the plain \\PN form, column 1 of \\PNset).
"""
import os
import re
import sys

PNSET = re.compile(r"\\PNset\{([^}]*)\}\{((?:[^{}]|\{[^{}]*\})*)\}")
USE = re.compile(r"\\PN(?:\[\d\])?\{([^}]*)\}")


def load(path):
    out = {}
    for line in open(path, errors="replace"):
        m = PNSET.search(line)
        if m:
            out[m.group(1)] = m.group(2).replace("\\ensuremath{-}", "-")
    return out


def pn_listing():
    draft, old_f = sys.argv[1], sys.argv[2]
    changed = "--changed" in sys.argv
    files = None
    if "--files" in sys.argv:
        files = sys.argv[sys.argv.index("--files") + 1].split(",")
    new = load(os.path.join(draft, "data", "numbers.tex"))
    old = load(old_f)
    names = files or sorted(f for f in os.listdir(draft) if f.endswith(".tex") and f not in ("pn_macros.tex",))
    for fn in names:
        for i, line in enumerate(open(os.path.join(draft, fn), errors="replace"), 1):
            if line.lstrip().startswith("%"):
                continue
            for k in USE.findall(line):
                o, n = old.get(k), new.get(k)
                if changed and o == n:
                    continue
                print(f"{fn}:{i}\t{k}\t{o}\t{n}")


if __name__ == "__main__":
    pn_listing()
