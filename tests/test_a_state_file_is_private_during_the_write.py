"""A state file that already exists is owner-only before the first byte.

Finding F3 of PACKAGE v5-agent-security-small. ``state_paths.write_text``
promises "no window in which it sits on disk group-readable", but
``os.open(..., FILE_MODE)`` applies the mode only when the file is CREATED.
For an existing legacy 0664 file the new content was written while the
file still sat 0664; the ``secure_file`` chmod ran only after the write.
``open_append`` had the same window (its own docstring names the POSIX
rule). Both now fchmod the descriptor before the first byte.

The mode is observed AT THE MOMENT OF THE WRITE, not only afterwards: a
file that ends 0600 after a chmod is not the promise -- the promise is
that it was never readable to a group member during the write.

Product callers: ``forge_watch.save_state`` (writes through
``state_paths.write_text``) and ``tool_trace.record`` (appends through
``state_paths.open_append``).

RED on origin/main: the observed mode during the write is 0o664.
"""

from __future__ import annotations

import os
import stat

import pytest

from delfin.agent import state_paths as sp


@pytest.fixture()
def group_umask():
    old = os.umask(0o002)
    try:
        yield
    finally:
        os.umask(old)


def _mode(path) -> int:
    return stat.S_IMODE(os.stat(path).st_mode)


class _ObservingFile:
    """Wrap a real file; record the file's mode on every write."""

    def __init__(self, inner, path, seen):
        self._inner = inner
        self._path = str(path)
        self._seen = seen

    def write(self, text):
        self._seen.append(_mode(self._path))
        return self._inner.write(text)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._inner.close()
        return False

    def __getattr__(self, name):
        return getattr(self._inner, name)


def _watch_fdopen(monkeypatch, path):
    seen: list[int] = []
    real = os.fdopen

    def fake(fd, mode="r", *a, **kw):
        return _ObservingFile(real(fd, mode, *a, **kw), path, seen)

    monkeypatch.setattr(os, "fdopen", fake)
    return seen


def test_write_text_on_an_existing_legacy_file_is_0600_during_the_write(
        tmp_path, group_umask, monkeypatch):
    """INPUT THAT FAILS IT: a pre-existing 0664 state file reused by
    write_text. On origin/main the mode seen at the first write is 0664."""
    target = tmp_path / "state" / "f.json"
    target.parent.mkdir(parents=True)
    target.write_text("old", encoding="utf-8")
    os.chmod(target, 0o664)
    assert _mode(target) == 0o664

    seen = _watch_fdopen(monkeypatch, target)
    sp.write_text(target, "new content")
    monkeypatch.undo()

    assert seen, "write_text wrote nothing"
    assert all(m == 0o600 for m in seen), (
        f"content was written while the file was {oct(seen[0])}")
    assert _mode(target) == 0o600
    assert target.read_text(encoding="utf-8") == "new content"


def test_a_fresh_state_file_is_0600_during_the_write_the_control(
        tmp_path, group_umask, monkeypatch):
    """Control: passes on origin/main and on the branch -- a newly created
    file already landed 0600 from os.open's mode argument."""
    target = tmp_path / "state" / "fresh.json"
    seen = _watch_fdopen(monkeypatch, target)
    sp.write_text(target, "hello")
    monkeypatch.undo()
    assert seen and all(m == 0o600 for m in seen), seen
    assert _mode(target) == 0o600


def test_open_append_on_an_existing_legacy_file_is_0600_during_the_write(
        tmp_path, group_umask, monkeypatch):
    """The sibling site inside this wave's file: an append to a legacy
    0664 log was written while the file was 0664."""
    target = tmp_path / "state" / "log.jsonl"
    target.parent.mkdir(parents=True)
    target.write_text("old\n", encoding="utf-8")
    os.chmod(target, 0o664)

    seen = _watch_fdopen(monkeypatch, target)
    with sp.open_append(target) as fh:
        fh.write("new line\n")
    monkeypatch.undo()

    assert seen, "open_append wrote nothing"
    assert all(m == 0o600 for m in seen), (
        f"append wrote while the file was {oct(seen[0])}")
    assert _mode(target) == 0o600
    assert "new line" in target.read_text(encoding="utf-8")


def test_forge_watch_save_state_is_private_during_the_write(
        tmp_path, group_umask, monkeypatch):
    """Product entry point: forge_watch.save_state writes through
    state_paths.write_text. A legacy 0664 state.json is rewritten by the
    watcher; its content must never sit group-readable during the write."""
    from delfin.agent import forge_watch

    target = tmp_path / "state" / "state.json"
    target.parent.mkdir(parents=True)
    target.write_text("{}", encoding="utf-8")
    os.chmod(target, 0o664)

    seen = _watch_fdopen(monkeypatch, target)
    forge_watch.save_state({"schema": "delfin.forge_watch/1",
                            "repos": {}, "handled": {"e1": 1.0}}, path=target)
    monkeypatch.undo()

    assert seen and all(m == 0o600 for m in seen), seen
    assert _mode(target) == 0o600
    assert "e1" in target.read_text(encoding="utf-8")


def test_tool_trace_record_is_private_during_the_append(
        tmp_path, group_umask, monkeypatch):
    """Product entry point: tool_trace.record appends through
    state_paths.open_append. A legacy 0664 trace file is appended to; the
    entry must never be written while the file is group-readable."""
    from delfin.agent import tool_trace

    monkeypatch.setattr(tool_trace, "_DIR", tmp_path / "tool_traces")
    target = tp = tool_trace.trace_path("s1")
    tp.parent.mkdir(parents=True)
    tp.write_text("", encoding="utf-8")
    os.chmod(tp, 0o664)

    seen = _watch_fdopen(monkeypatch, target)
    tool_trace.record("s1", tool="bash", output="y")
    monkeypatch.undo()

    assert seen and all(m == 0o600 for m in seen), seen
    assert _mode(target) == 0o600
