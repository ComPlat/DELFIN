#!/usr/bin/env python3
"""numbers_diff.py OLD_numbers.tex NEW_numbers.tex [PREFIX ...] -- changed \\PNset values (first field) per key.

Prints key, old, new, new-old for every key under the prefixes whose value changed, plus keys only in one file.
"""
import re
import sys

RX = re.compile(r"^\\PNset\{([^}]*)\}\{([^}]*)\}")


def load(p):
    d = {}
    for ln in open(p, encoding="utf-8"):
        m = RX.match(ln)
        if m:
            d[m.group(1)] = m.group(2)
    return d


def num(s):
    try:
        return float(s)
    except ValueError:
        return None


def run_diff():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    pre = tuple(sys.argv[3:]) or ("",)
    keys = sorted(k for k in set(a) | set(b) if k.startswith(pre))
    only_a = [k for k in keys if k not in b]
    only_b = [k for k in keys if k not in a]
    ch = 0
    for k in keys:
        if k in a and k in b and a[k] != b[k]:
            x, y = num(a[k]), num(b[k])
            d = f"{y - x:+.3f}" if x is not None and y is not None else ""
            print(f"{k}\t{a[k]}\t{b[k]}\t{d}")
            ch += 1
    print(f"# changed {ch}, only old {len(only_a)}, only new {len(only_b)} (of {len(keys)} keys)", file=sys.stderr)
    for k in only_a[:20]:
        print(f"# only old: {k}", file=sys.stderr)
    for k in only_b[:20]:
        print(f"# only new: {k}", file=sys.stderr)


if __name__ == "__main__":
    run_diff()
