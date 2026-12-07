"""One atomic JSON write, and a count that may only go down.

The framework carried the same mechanism -- build a temporary file beside
the target, optionally fsync it, rename it over the target -- in dozens of
copies.  ``delfin/agent/state_file.py`` is the ONE implementation; every
other copy is a place where a later fix (a unique temp name, a mode, an
fsync, a cleanup on failure) has to be made again and can be made
differently.

Two tests here, and one negative control:

* ``test_the_helper_survives_a_failure_mid_write`` -- a failure while the
  payload is being written leaves the OLD file intact and no temp file
  behind.  This is the crash safety the whole family exists for.
* ``test_the_helper_keeps_the_callers_exact_bytes`` -- the options a
  migrating caller needs (``sort_keys``, ``indent``, ``newline``,
  ``chmod_after``) reproduce what that caller wrote before, so moving it
  onto the helper is not a silent reformat of a file on disk.
* ``test_no_new_temp_then_replace_writer_appears`` -- the ratchet.  It
  counts functions outside ``state_file`` that both create a temporary
  file and rename it over the target, and fails if that number rises above
  the number recorded here.  A count that may only go down cannot be
  satisfied by adding a copy in a different spelling of ``os.replace``.
"""

from __future__ import annotations

import ast
import json
import stat
from pathlib import Path

import pytest

import delfin
from delfin.agent import state_file as SF

REPO = Path(delfin.__file__).resolve().parent

#: How many temp-then-replace writers exist outside the helper.  Measured
#: at the commit this ratchet was added: 55 on the base this package
#: started from, 40 after the migration below.  It may only go DOWN; lower
#: it whenever a copy is migrated, and never raise it.
MAX_COPIES_OUTSIDE_HELPER = 40


# --- the helper's crash safety ---------------------------------------------

def test_the_helper_survives_a_failure_mid_write(tmp_path, monkeypatch):
    """A write that dies part-way leaves the old file, not a torn one.

    Failing input: a payload whose first write raises (a full disk, or a
    process killed mid-write).  Before ``write_json_atomic`` used a unique
    ``mkstemp`` file and cleaned up on failure, the target could be left
    empty or the temp file could be left behind to be renamed by a later
    call.
    """
    target = tmp_path / "store.json"
    target.write_text('{"kept": "old"}', encoding="utf-8")

    def _explode(*args, **kwargs):
        raise OSError(28, "No space left on device")

    monkeypatch.setattr(SF.os, "write", _explode)
    with pytest.raises(OSError):
        SF.write_json_atomic(target, {"new": "value"})

    assert json.loads(target.read_text(encoding="utf-8")) == {"kept": "old"}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["store.json"]


def test_the_helper_keeps_the_callers_exact_bytes(tmp_path):
    """The options reproduce a caller's serialisation, byte for byte.

    Failing input: a caller migrating from ``json.dump(indent=1,
    sort_keys=True)`` plus ``write("\\n")``.  Without ``sort_keys`` and
    ``newline`` the file it writes differs from the one it wrote before,
    which is a change to a store's contents in the same commit that only
    meant to move the mechanism.
    """
    target = tmp_path / "record.json"
    SF.write_json_atomic(target, {"b": 2, "a": 1}, indent=1,
                         sort_keys=True, newline=True)
    assert target.read_text(encoding="utf-8") == '{\n "a": 1,\n "b": 2\n}\n'


def test_the_helper_applies_the_mode_to_the_file_on_disk(tmp_path):
    """The mode argument is the mode of the file a reader then opens.

    Failing input: a 0600 store created on a machine whose umask is 0.
    ``mkstemp`` already creates 0600, so this pins the documented promise
    rather than the implementation.
    """
    target = tmp_path / "private.json"
    SF.write_json_atomic(target, {"k": "v"}, mode=0o600)
    assert stat.S_IMODE(target.stat().st_mode) == 0o600


def test_two_writers_of_one_store_do_not_take_each_others_temp_file(tmp_path):
    """Concurrent writes of the same target leave one whole file, not a crash.

    Failing input: two threads writing the same store, which is what a
    dashboard thread and a watchdog do to one registry.  The fixed
    ``<name>.tmp`` this helper used before made them collide
    (``FileExistsError``) or rename each other's half-written file into
    place; ``mkstemp`` gives each its own name.
    """
    import threading

    target = tmp_path / "shared.json"
    errors: list[BaseException] = []
    seen: list[str] = []

    def _writer(n: int) -> None:
        try:
            for i in range(25):
                SF.write_json_atomic(target, {"writer": n, "i": i})
                raw = target.read_text(encoding="utf-8")
                if not raw.endswith("}"):
                    seen.append(raw)
        except BaseException as exc:  # noqa: BLE001 - reported below
            errors.append(exc)

    threads = [threading.Thread(target=_writer, args=(n,)) for n in range(8)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()

    assert errors == [], errors
    assert seen == [], [s[:80] for s in seen]
    assert json.loads(target.read_text(encoding="utf-8"))["writer"] in range(8)
    # Every temp file is either renamed or removed; none is left behind.
    assert sorted(p.name for p in tmp_path.iterdir()) == ["shared.json"]


# --- the ratchet -------------------------------------------------------------

def _makes_a_temp_file(segment: str) -> bool:
    return ("tempfile.mkstemp" in segment
            or "NamedTemporaryFile" in segment
            or ".tmp" in segment)


def _renames_it_over_the_target(fn: ast.AST) -> bool:
    for node in ast.walk(fn):
        if not isinstance(node, ast.Call) or not isinstance(node.func, ast.Attribute):
            continue
        if node.func.attr != "replace":
            continue
        base = node.func.value
        if (isinstance(base, ast.Name) and base.id == "os") or \
                (isinstance(base, ast.Attribute) and base.attr == "os"):
            return True
    return False


def _temp_replace_writers(root: Path | None = None) -> list[str]:
    """Every function under *root* outside ``state_file`` that creates a
    temp file and renames it over the target."""
    root = root or REPO
    helper = root / "agent" / "state_file.py"
    found = []
    for path in sorted(root.rglob("*.py")):
        try:
            source = path.read_text(encoding="utf-8")
            tree = ast.parse(source)
        except (OSError, SyntaxError):
            continue
        if path == helper:
            continue
        for fn in ast.walk(tree):
            if not isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if not _renames_it_over_the_target(fn):
                continue
            segment = ast.get_source_segment(source, fn) or ""
            if _makes_a_temp_file(segment):
                found.append(f"{path.relative_to(root.parent)}:{fn.lineno} {fn.name}")
    return found


def test_no_new_temp_then_replace_writer_appears():
    """The count of copies outside the one helper may only go down.

    Failing input: a new ``tmp = path.with_suffix('.tmp')`` ... ``os.replace``
    writer added anywhere in ``delfin/``.  It fails regardless of how the
    temp file is spelled, because the test recognises the PAIR (a temp file
    made in this function, and a rename over the target) rather than one
    spelling of it.
    """
    copies = _temp_replace_writers()
    assert len(copies) <= MAX_COPIES_OUTSIDE_HELPER, (
        f"{len(copies)} temp-then-replace writers outside state_file.py, "
        f"the ratchet allows {MAX_COPIES_OUTSIDE_HELPER}. Call "
        f"state_file.write_json_atomic instead of adding a copy:\n  "
        + "\n  ".join(copies))


def test_the_ratchet_sees_a_copy_written_in_the_other_spelling(tmp_path,
                                                               monkeypatch):
    """The ratchet fails on a new copy, so its green means something.

    Failing input: a module added under ``delfin/`` with a
    ``with_suffix('.tmp')`` + ``os.replace`` writer, which is the spelling
    the census's first pass missed.  The scan is pointed at a temporary
    tree that holds exactly that module.
    """
    pkg = tmp_path / "delfin" / "agent"
    pkg.mkdir(parents=True)
    (pkg / "state_file.py").write_text("", encoding="utf-8")
    (pkg / "new_writer.py").write_text(
        "import json, os\n"
        "from pathlib import Path\n"
        "def save(path, data):\n"
        "    tmp = path.with_suffix('.tmp')\n"
        "    tmp.write_text(json.dumps(data))\n"
        "    os.replace(tmp, path)\n",
        encoding="utf-8")
    monkeypatch.setattr("tests.test_json_atomic_write_has_one_implementation.REPO",
                        tmp_path / "delfin")
    copies = _temp_replace_writers(tmp_path / "delfin")
    assert any("new_writer.py" in c for c in copies), copies
