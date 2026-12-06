"""One atomic JSON write, and the count of hand-written copies only goes down.

``agent/state_file.write_json_atomic`` is the one place that writes a JSON
store without a reader ever seeing half of it. Two properties are pinned
here because each was a defect, not a hypothetical:

* the temporary file name is unique per call. With a fixed
  ``<name>.tmp`` two processes writing one store share one name; the
  second ``unlink`` removes the first's half-written file and the first
  ``os.replace`` then fails, so its update is lost. Measured on the base
  helper: 10 of 10 concurrent writes left one value behind.
* a failure while the content is being written leaves the OLD file
  intact and no temporary file behind -- that is what the atomic write is
  for, and the base left a stray ``.tmp`` when ``json.dumps`` raised.

And the ratchet: the number of functions that build their own temp file
and rename it is counted from the source with ``ast`` and may only fall.
A writer that needs something the helper lacks extends the helper; a
second implementation of the same write is what this number counts.
"""

from __future__ import annotations

import ast
import json
import threading
from pathlib import Path

from delfin.agent import state_file as SF

REPO = Path(__file__).resolve().parents[1]


def test_a_failure_mid_write_leaves_the_old_file_and_no_temp_behind(tmp_path):
    """RED on the base: it wrote ``<name>.tmp`` and left it behind."""
    p = tmp_path / "store.json"
    SF.write_json_atomic(p, {"kept": True})

    class Unserialisable:
        pass

    try:
        SF.write_json_atomic(p, {"bad": Unserialisable()})
    except TypeError:
        pass
    else:  # pragma: no cover - json.dumps must refuse this
        raise AssertionError("json.dumps accepted an unserialisable value")

    assert json.loads(p.read_text()) == {"kept": True}, "the old file survives"
    leftovers = [q.name for q in tmp_path.iterdir() if q.name != "store.json"]
    assert leftovers == [], f"a refused write left {leftovers} behind"


def test_two_writers_of_one_store_do_not_lose_an_update(tmp_path):
    """RED on the base: a shared ``<name>.tmp`` name lost one of them."""
    p = tmp_path / "store.json"
    SF.write_json_atomic(p, {"n": 0})
    errors: list[BaseException] = []
    start = threading.Barrier(4)

    def writer(i: int) -> None:
        start.wait()
        try:
            SF.write_json_atomic(p, {"n": i, "pad": "x" * 200_000})
        except BaseException as exc:  # noqa: BLE001 - reported below
            errors.append(exc)

    threads = [threading.Thread(target=writer, args=(i,)) for i in range(4)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errors == [], f"a concurrent write raised: {errors!r}"
    assert isinstance(json.loads(p.read_text()).get("n"), int), "one whole file"
    assert [q.name for q in tmp_path.iterdir()] == ["store.json"], "no leftovers"


# --- the ratchet -----------------------------------------------------------

# Measured 2026-12-06: the base tree counts 108 functions that build a
# temp file and rename it; this branch migrated one of them
# (``bash_jobs._atomic_write_json``), so the ceiling is 107. Migrating a
# writer onto the helper lowers this number: lower it in the same commit.
# The count is AST-based and includes a few functions that merely mention
# a ``.tmp`` name; that costs nothing, because the ratchet only has to
# move in one direction from a number measured on the base.
MAX_HAND_WRITTEN = 107

_TEMP_ATTRS = {"mkstemp", "NamedTemporaryFile", "mktemp",
               "with_suffix", "with_name"}


def _is_hand_written_temp_and_rename(node: ast.AST) -> bool:
    creates = replaces = False
    for child in ast.walk(node):
        if isinstance(child, ast.Call) and isinstance(child.func, ast.Attribute):
            if child.func.attr in _TEMP_ATTRS:
                creates = True
            if child.func.attr in {"replace", "rename"}:
                replaces = True
        if isinstance(child, ast.Constant) and isinstance(child.value, str) \
                and ".tmp" in child.value:
            creates = True
    return creates and replaces


def _sites(root: Path) -> list[str]:
    found: list[str] = []
    for path in sorted(root.rglob("*.py")):
        rel = path.relative_to(root.parent).as_posix()
        if rel == "delfin/agent/state_file.py":
            continue  # the one implementation counts nowhere else
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) \
                    and _is_hand_written_temp_and_rename(node):
                found.append(f"{rel}:{node.lineno} {node.name}")
    return found


def test_the_ratchet_counts_only_down():
    sites = _sites(REPO / "delfin")
    detail = "\n".join(sites)
    assert len(sites) <= MAX_HAND_WRITTEN, (
        f"{len(sites)} hand-written temp+rename writes, ceiling "
        f"{MAX_HAND_WRITTEN}. Extend "
        f"delfin/agent/state_file.write_json_atomic instead:\n{detail}")


def test_the_ratchet_sees_the_pattern_it_counts(tmp_path):
    """A control: an assertion that cannot fail is not a test."""
    sample = tmp_path / "sample.py"
    sample.write_text(
        "import os\n"
        "def a(p, d):\n"
        "    t = p.with_suffix(p.suffix + '.tmp')\n"
        "    t.write_text('{}')\n"
        "    os.replace(t, p)\n"
        "def b(p):\n"
        "    return p\n", encoding="utf-8")
    sites = _sites(tmp_path)
    assert [s.split()[-1] for s in sites] == ["a"], sites
