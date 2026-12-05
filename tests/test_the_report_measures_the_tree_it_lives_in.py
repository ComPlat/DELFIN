"""The report's verdicts come from the tree it lives in, not from the import.

WHY THIS FILE EXISTS. `scripts/specialist_acceptance.py` was measured on
2026-12-04 on a copy of the tree with a second checkout of `delfin` placed
first on `PYTHONPATH` -- a sibling worktree, a stale install, a harness on the
path. The sibling's `validate_preset` appended a marker problem and the
report printed that marker in a row: the table's verdicts were being decided
by whichever `delfin` the interpreter imported, while the rows themselves were
read from the tree. A gate whose judgement depends on the search path cannot
be a gate for the tree it lives in, and that is item 4's "machine-bound"
half at its root: `sys.path[0]` for a script is its own directory
(`scripts/`), never the repository root.

The rows alone cannot show this -- `_pack_agents_dir` already prefers the
tree -- so this test tampers with the SIBLING's `validate_preset`, not the
tree's, and asserts that the report does not repeat what the sibling says.

Driven through the command a person runs, in a child with a private home.
"""
from __future__ import annotations

import pathlib
import shutil
import subprocess
import sys

REPO = pathlib.Path(__file__).resolve().parent.parent

#: Appended to the SIBLING copy's subagents.py. A verdict no shipped preset
#: can produce, so finding it in the report names exactly one source.
_MARKER = "zz-marker-from-a-different-checkout"
_SIBLING_PATCH = f'''

_zz_original_validate_preset = validate_preset


def validate_preset(path_or_text):
    return list(_zz_original_validate_preset(path_or_text)) + ["{_MARKER}"]
'''


def _copy_tree(dest: pathlib.Path) -> pathlib.Path:
    """A copy of everything the report reads, and its own doc."""
    shutil.copytree(REPO / "delfin", dest / "delfin",
                    ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    (dest / "scripts").mkdir(parents=True)
    for name in ("specialist_acceptance.py", "routing_matrix_w43s1.py"):
        shutil.copy2(REPO / "scripts" / name, dest / "scripts" / name)
    (dest / "docs").mkdir(parents=True)
    shutil.copy2(REPO / "docs" / "SPECIALIST_ACCEPTANCE.md",
                 dest / "docs" / "SPECIALIST_ACCEPTANCE.md")
    (dest / "tests" / "fixtures").mkdir(parents=True)
    shutil.copy2(REPO / "tests" / "fixtures" / "specialist_routing_w43s1.yaml",
                 dest / "tests" / "fixtures" / "specialist_routing_w43s1.yaml")
    return dest


def _run(tree: pathlib.Path, tmp_path: pathlib.Path, *args: str,
         path_first: pathlib.Path | None = None) -> subprocess.CompletedProcess:
    """Run *tree*'s own command with a private home.

    ``path_first`` is a second checkout of ``delfin`` put BEFORE the tree on
    ``PYTHONPATH``: what the interpreter would import instead of the tree's.
    """
    import os
    from conftest import child_env
    env = child_env(tmp_path)
    env["PYTHONPATH"] = (f"{path_first}{os.pathsep}{tree}"
                         if path_first else str(tree))
    return subprocess.run(
        [sys.executable, str(tree / "scripts" / "specialist_acceptance.py"), *args],
        cwd=str(tree), capture_output=True, text=True, timeout=600, env=env)


def test_a_sibling_checkout_on_the_path_cannot_decide_a_row(tmp_path):
    """FALSIFIED by the marker appearing in the report.

    Measured on the pre-fix script: with the sibling first on PYTHONPATH the
    marker was printed, so every `load` cell was the sibling's opinion. The
    table must be the tree's own answer whichever `delfin` the path resolves.
    """
    mine = _copy_tree(tmp_path / "mine")
    sibling = _copy_tree(tmp_path / "sibling")
    target = sibling / "delfin" / "agent" / "subagents.py"
    target.write_text(target.read_text(encoding="utf-8") + _SIBLING_PATCH,
                      encoding="utf-8")

    proc = _run(mine, tmp_path, "--stdout", path_first=sibling)
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-1200:]
    rows = [ln for ln in proc.stdout.splitlines() if ln.startswith("| `")]
    assert rows, "the report printed no rows at all:\n" + proc.stdout[-800:]
    assert _MARKER not in proc.stdout, (
        "the report printed a verdict belonging to the checkout on "
        "PYTHONPATH, not to the tree it lives in -- every row's `load` cell "
        "is then another tree's opinion.\n"
        "offending row: "
        + next(ln for ln in rows if _MARKER in ln))


def test_the_sensible_case_still_reports_ok(tmp_path):
    """The control, and the reason the assertion above can fail at all.

    Without the sibling, the same shipped presets must still be reported with
    no problem -- so the test above fails on the marker and not on a report
    that is broken for some other reason. Green on both sides.
    """
    mine = _copy_tree(tmp_path / "mine")
    proc = _run(mine, tmp_path, "--stdout")
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-1200:]
    rows = [ln for ln in proc.stdout.splitlines() if ln.startswith("| `")]
    assert rows, "the report printed no rows at all:\n" + proc.stdout[-800:]
    healthy = [ln for ln in rows if ln.rstrip().endswith("| ok |")]
    assert healthy, (
        "no row reports a healthy load; the control would then pass for the "
        "wrong reason:\n" + "\n".join(rows[:5]))
