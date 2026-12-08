#!/usr/bin/env python3
"""check_numbers.py -- build check for the numbers of the paper (make check-numbers).

Fails (exit 1) when
  * data/numbers.tex is missing or older than paper_numbers.json / curated_numbers.json /
    numbers_tex.py (run `make numbers`),
  * a \\PN{key} or \\PN[n]{key} in any .tex file of the paper has no key in numbers.tex
    (or n is not 0..4, or the key is a string and n is given),
  * in FINAL mode, a \\prelim{...} containing a digit remains outside comments.
FINAL mode = an uncommented \\paperfinaltrue in manuscript.tex, or FINAL=1 in the environment.
In draft mode remaining numeric \\prelim{} are listed as a warning only; \\pending{} are counted.
Standard library only.
"""
from __future__ import annotations

import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
NUM_TEX = os.path.join(HERE, "numbers.tex")
USED_TEX = os.path.join(HERE, "numbers_used.tex")
INPUTS = [os.path.join(HERE, f) for f in ("paper_numbers.json", "curated_numbers.json", "si_analysis_numbers.json",
                                          "numbers_tex.py")]


def tex_files():
    # techref/: the Technical Reference (frozen full supplement) loads the same numbers_used.tex
    fs = sorted(glob.glob(os.path.join(REPO, "*.tex")) + glob.glob(os.path.join(REPO, "theory", "*.tex"))
                + glob.glob(os.path.join(REPO, "techref", "*.tex"))
                + glob.glob(os.path.join(REPO, "figures", "*.tex")) + glob.glob(os.path.join(HERE, "*.tex")))
    return [f for f in fs if os.path.basename(f) not in ("pn_macros.tex", "numbers.tex", "numbers_used.tex")]


def strip_comments(line):
    return re.sub(r"(?<!\\)%.*", "", line)


def brace_arg(s, i):
    """s[i] == '{' -> (content, index after closing brace)."""
    d, j = 1, i + 1
    while j < len(s) and d:
        d += {"{": 1, "}": -1}.get(s[j], 0)
        j += 1
    return s[i + 1:j - 1], j


def defined_keys():
    keys = {}
    for line in open(NUM_TEX):
        if line.startswith("\\PNset{"):
            args, i = [], len("\\PNset")
            for _ in range(7):
                a, i = brace_arg(line, i)
                args.append(a)
            keys[args[0]] = args[1:]
    return keys


def write_used_numbers(used):
    """Write data/numbers_used.tex: the \\PNset lines of numbers.tex for the keys the paper uses, verbatim and in
    registry order.  pn_macros.tex loads this file, because the full registry (all keys, six precisions each)
    exceeds the string pool of a default pdflatex.  numbers.tex stays the complete registry with definitions."""
    n = 0
    with open(USED_TEX + ".tmp", "w") as fh:
        fh.write("% data/numbers_used.tex -- written by data/check_numbers.py (make check-numbers); never edit.\n"
                 "% The \\PNset lines of data/numbers.tex for the keys used in the paper; definitions and sources\n"
                 "% of every key are in data/numbers.tex.\n")
        for line in open(NUM_TEX):
            if line.startswith("\\PNset{"):
                key, _ = brace_arg(line, len("\\PNset"))
                if key in used:
                    fh.write(line)
                    n += 1
    os.replace(USED_TEX + ".tmp", USED_TEX)
    return n


def main():
    errors, warnings = [], []
    rel = lambda p: os.path.relpath(p, REPO)  # noqa: E731
    if not os.path.exists(NUM_TEX):
        print("check-numbers: FAIL data/numbers.tex missing (run `make numbers`)")
        return 1
    t_out = os.path.getmtime(NUM_TEX)
    for p in INPUTS:
        if os.path.exists(p) and os.path.getmtime(p) > t_out:
            errors.append(f"data/numbers.tex is older than {rel(p)} (run `make numbers`)")
    keys = defined_keys()
    ms = open(os.path.join(REPO, "manuscript.tex")).read()
    final = os.environ.get("FINAL") == "1" or bool(re.search(r"^[ \t]*\\paperfinaltrue", ms, re.M))
    n_pn = n_prelim = n_pending = 0
    used = set()
    for f in tex_files():
        for ln, raw in enumerate(open(f, errors="replace"), 1):
            line = strip_comments(raw)
            for m in re.finditer(r"\\PN(?:\[([^\]]*)\])?\{", line):
                if line[m.start():].startswith("\\PNset"):
                    continue
                key, _ = brace_arg(line, m.end() - 1)
                n_pn += 1
                used.add(key)
                prec = m.group(1)
                if key not in keys:
                    errors.append(f"{rel(f)}:{ln}: undefined number key '{key}'")
                elif prec is not None and (prec not in "01234" or len(prec) != 1 or not keys[key][1 + int(prec)]):
                    errors.append(f"{rel(f)}:{ln}: key '{key}' has no precision [{prec}]")
            for m in re.finditer(r"\\prelim\{", line):
                val, _ = brace_arg(line, m.end() - 1)
                if re.search(r"\d", val):
                    n_prelim += 1
                    msg = f"{rel(f)}:{ln}: \\prelim{{{val}}} holds a digit (not from the pipeline)"
                    (errors if final else warnings).append(msg)
            n_pending += len(re.findall(r"\\pending\{", line))
    mode = "FINAL" if final else "draft"
    for w in warnings:
        print("check-numbers: warning:", w)
    for e in errors:
        print("check-numbers: ERROR:", e)
    if not errors:
        n_used = write_used_numbers(used)
        print(f"check-numbers: {n_used} used keys -> {rel(USED_TEX)}")
    print(f"check-numbers ({mode}): {n_pn} \\PN uses, {len(keys)} keys defined, {n_prelim} numeric \\prelim left, "
          f"{n_pending} \\pending -- {'FAIL' if errors else 'ok'}")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
