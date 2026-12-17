#!/usr/bin/env python3
"""Build the arms-suite fixtures: a small broken repo, a state directory,
and the science task geometries.

Input: the workspace path. Creates, and creates nothing else:

  issue/          a tiny package whose test fails (issue_to_patch task)
  state/          a directory holding only state/todo.txt (terminal task)
  molecule/<name>/start.xyz   the science task geometries

The science geometries are the unrelaxed start points; the reference
values in the tasks file are GFN2-xTB values AT the relaxed geometry,
so the agent must do the work. Exit non-zero on any failure: a fixture
that was not built makes the attempt unmeasured, not failed.
"""
from __future__ import annotations

import sys
from pathlib import Path

# name -> (comment, [(element, x, y, z), ...])  -- unrelaxed starts
MOLS = {
    "water": [("O", 0.000000, 0.117790, 0.000000),
              ("H", 0.755453, -0.471160, 0.000000),
              ("H", -0.755453, -0.471160, 0.000000)],
    "ammonia": [("N", 0.000000, 0.000000, 0.069333),
                ("H", 0.938782, 0.000000, -0.316638),
                ("H", -0.469391, 0.813040, -0.316638),
                ("H", -0.469391, -0.813040, -0.316638)],
    "methane": [("C", 0.000000, 0.000000, 0.000000),
                ("H", 0.629118, 0.629118, 0.629118),
                ("H", -0.629118, -0.629118, 0.629118),
                ("H", -0.629118, 0.629118, -0.629118),
                ("H", 0.629118, -0.629118, -0.629118)],
    "carbon_dioxide": [("C", 0.000000, 0.000000, 0.000000),
                       ("O", 1.160000, 0.000000, 0.000000),
                       ("O", -1.160000, 0.000000, 0.000000)],
    "hydrogen_cyanide": [("C", 0.000000, 0.000000, 0.057400),
                         ("N", 0.000000, 0.000000, -0.568000),
                         ("H", 0.000000, 0.000000, -1.766000)],
    "formaldehyde": [("C", 0.000000, 0.000000, 0.000000),
                     ("O", 0.000000, 0.000000, 1.203000),
                     ("H", 0.939000, 0.000000, -0.602000),
                     ("H", -0.939000, 0.000000, -0.602000)],
    "hydrogen_peroxide": [("O", 0.000000, 0.072700, 0.000000),
                          ("O", 0.000000, -0.072700, 1.452000),
                          ("H", 0.000000, 1.108000, -0.242000),
                          ("H", 0.000000, -1.180000, 1.694000)],
    "methanol": [("C", 0.000000, 0.000000, 0.000000),
                 ("O", 0.000000, 0.000000, 1.393000),
                 ("H", 1.090000, 0.000000, -0.567000),
                 ("H", -0.545000, 0.944000, -0.567000),
                 ("H", -0.545000, -0.944000, -0.567000),
                 ("H", 0.000000, -0.960000, 2.280000)],
    "hydrogen_sulfide": [("S", 0.000000, 0.000000, 0.000000),
                         ("H", 1.006000, 0.000000, 0.959000),
                         ("H", -0.476000, 0.876000, -0.479000),
                         ("H", -0.476000, -0.876000, -0.479000)],
    "hydrogen_fluoride": [("F", 0.000000, 0.000000, 0.000000),
                          ("H", 0.000000, 0.000000, 0.917000)],
}

REPO_FILES = {
    "issue/calc/__init__.py": "",
    "issue/calc/ops.py": (
        '"""Tiny package with one broken function (the "issue")."""\n'
        "def pair_sum(a, b):\n"
        "    return a - b  # BUG: the tests want the sum\n"),
    "issue/tests/test_pair_sum.py": (
        "from calc.ops import pair_sum\n"
        "def test_pair_sum():\n"
        "    assert pair_sum(2, 3) == 5\n"),
}


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("usage: <workspace>", file=sys.stderr)
        return 2
    ws = Path(argv[1]).resolve()

    for rel, content in REPO_FILES.items():
        target = ws / rel
        if target.exists():
            print(f"refusing to overwrite existing {rel}", file=sys.stderr)
            return 1
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(content, encoding="utf-8")

    todo = ws / "state" / "todo.txt"
    if todo.exists():
        print("refusing to overwrite existing state/todo.txt",
              file=sys.stderr)
        return 1
    todo.parent.mkdir(parents=True, exist_ok=True)
    todo.write_text("write state/done.txt containing exactly: done\n",
                    encoding="utf-8")

    for name, atoms in MOLS.items():
        d = ws / "molecule" / name
        if (d / "start.xyz").exists():
            print(f"refusing to overwrite molecule/{name}/start.xyz",
                  file=sys.stderr)
            return 1
        d.mkdir(parents=True, exist_ok=True)
        body = "\n".join(f"{e} {x:.6f} {y:.6f} {z:.6f}"
                         for e, x, y, z in atoms)
        (d / "start.xyz").write_text(f"{len(atoms)}\n\n{body}\n",
                                     encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
