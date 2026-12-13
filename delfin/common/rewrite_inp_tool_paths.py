#!/usr/bin/env python3
"""Rewrite ProgExt / --xtb-cmd paths of one ORCA input to the staged copy.

Called by submit_delfin.sh Section 7b's rewrite_inp_tool_paths with the
staged path map in DELFIN_STAGED_PATH_MAP: the same remap_staged helper the
in-job resolvers use, so the pre-run INP and every workspace-copied INP are
rewritten by the one mechanism (review point B6) rather than a second,
sed-shaped rule. Only lines naming ProgExt or --xtb-cmd move; the rest of
the file passes through byte-identical.

Usage: python3 rewrite_inp_tool_paths.py <input-file>
"""
import sys

from delfin.common.staged_paths import remap_staged


def main() -> int:
    path = sys.argv[1]
    with open(path, encoding="utf-8", errors="replace") as handle:
        lines = handle.readlines()
    out = []
    for line in lines:
        if "ProgExt \"" in line or "--xtb-cmd " in line:
            line = remap_staged(line)
        out.append(line)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("".join(out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
