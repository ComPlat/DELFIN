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
#: started from, 38 after the migration below (capacity._mark_unknown
#: moved too, review of #1114).  It may only go DOWN; lower it whenever a
#: copy is migrated, and never raise it.
MAX_COPIES_OUTSIDE_HELPER = 38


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
    with pytest.raises(OSError) as caught:
        SF.write_json_atomic(target, {"new": "value"})
    # The caller sees the WRITE's error, not a follow-on one from the
    # cleanup path: errno 28 is what "No space left on device" means, and a
    # failure that re-raises something else (an EBADF from a double close,
    # a FileNotFoundError from renaming an unlinked temp file) hides the
    # cause from whoever reads the traceback.
    assert caught.value.errno == 28, caught.value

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


def test_a_failed_rename_removes_its_temp_file_and_keeps_the_target(tmp_path):
    """The second failure path: the rename itself fails.

    Failing input: ``os.replace`` raising (a directory that turned
    read-only, a cross-device rename) after the payload was written in
    full.  The caller must see the error, the OLD file must survive, and
    the temp file must be gone -- a temp file left behind is a later call
    renaming a stale file into place.  Kills the mutant that drops
    ``_unlink_quietly`` on this path.
    """
    target = tmp_path / "store.json"
    target.write_text('{"kept": "old"}', encoding="utf-8")

    def _fail(src, dst):
        raise OSError(18, "Invalid cross-device link")

    real_replace = SF.os.replace
    SF.os.replace = _fail
    try:
        with pytest.raises(OSError):
            SF.write_json_atomic(target, {"new": "value"})
    finally:
        SF.os.replace = real_replace

    assert json.loads(target.read_text(encoding="utf-8")) == {"kept": "old"}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["store.json"]


def test_a_failed_write_of_the_payload_removes_its_temp_file(tmp_path):
    """The first failure path: the payload write fails after mkstemp.

    Failing input: ``json.dumps`` raising (a value JSON cannot represent,
    without a ``default=``) after the temp file exists.  The old file must
    survive and no temp file may stay behind.  Kills the mutant that drops
    ``_unlink_quietly`` here.
    """
    target = tmp_path / "store.json"
    target.write_text('{"kept": "old"}', encoding="utf-8")

    class _Unserialisable:
        pass

    with pytest.raises(TypeError):
        SF.write_json_atomic(target, {"bad": _Unserialisable()})

    assert json.loads(target.read_text(encoding="utf-8")) == {"kept": "old"}
    assert sorted(p.name for p in tmp_path.iterdir()) == ["store.json"]


def test_fsync_dir_syncs_the_directory_the_target_lives_in(tmp_path,
                                                           monkeypatch):
    """``fsync_dir`` is a durability promise about the DIRECTORY.

    Failing input: a crash after the rename, on a filesystem that has not
    committed the directory entry -- the file is there and its name is
    not.  The payload itself is fsynced either way (``os.fsync`` at the
    end of the write), so the flag is measured where it acts: exactly one
    MORE sync, and on a directory, when it is on.  Kills the mutant that
    negates the condition.
    """
    synced: list[str] = []
    real_fsync = SF.os.fsync

    def _record(fd):
        try:
            synced.append("dir" if Path(f"/proc/self/fd/{fd}").is_dir()
                          else "file")
        except OSError:
            synced.append("?")
        real_fsync(fd)

    monkeypatch.setattr(SF.os, "fsync", _record)
    target = tmp_path / "store.json"

    SF.write_json_atomic(target, {"a": 1})
    without = list(synced)
    synced.clear()
    SF.write_json_atomic(target, {"a": 1}, fsync_dir=True)

    assert without.count("dir") == 0, without
    assert synced.count("dir") == 1, synced
    assert len(synced) == len(without) + 1, (without, synced)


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


def test_a_writer_that_used_json_dump_keeps_ascii_bytes(tmp_path):
    """Thirteen writers used json.dump's default ensure_ascii=True; through
    the helper they must still write \\u00e4 for an umlaut, or a reader that
    decodes with the locale reads a different file (review of #1114)."""
    from delfin.agent.swarm import rework
    target = tmp_path / "r.json"
    SF.write_json_atomic(target, {"note": "Bür\u2014o"}, indent=1,
                         ensure_ascii=True)
    raw = target.read_bytes()
    assert raw.isascii(), raw
    assert b"\\u00fc" in raw and b"\\u2014" in raw, raw
    # CONTROL: the helper's own default keeps UTF-8 for its first callers.
    SF.write_json_atomic(target, {"note": "Bür"}, indent=1)
    assert "ü".encode() in target.read_bytes()


#: The writers that used json.dump (ensure_ascii=True) before they moved to
#: the helper: each call keeps the flag, so their bytes did not change.
_ASCII_WRITERS = (
    "agent/loops.py", "agent/refusal_memory.py", "agent/remote_gate.py",
    "agent/repair.py", "agent/scheduler.py", "agent/swarm/autoscale.py",
    "agent/swarm/capacity.py", "agent/swarm/land_delta.py",
    "agent/swarm/rework.py", "dashboard/kept_agent_sessions.py",
    "dashboard/turn_record.py", "dashboard/window_state.py",
    "tools/chain_state.py",
)


@pytest.mark.parametrize("rel", _ASCII_WRITERS)
def test_each_migrated_json_dump_writer_keeps_ensure_ascii(rel):
    import ast
    tree = ast.parse((REPO / rel).read_text(encoding="utf-8"))
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and getattr(n.func, "id", getattr(n.func, "attr", "")) == "write_json_atomic"]
    assert calls, rel
    for c in calls:
        flag = [k for k in c.keywords if k.arg == "ensure_ascii"]
        assert flag and getattr(flag[0].value, "value", None) is True, (
            f"{rel}:{c.lineno} writes through the helper without "
            "ensure_ascii=True: its bytes change for non-ASCII text")
