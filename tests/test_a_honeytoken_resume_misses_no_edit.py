"""The bounded honeytoken scan resumes only where nothing before the offset
can have changed, and says each finding once (review of #1085).

Every case drives ``honeytoken.scan`` -- the guard's entry -- with the
incremental state of a previous pass, on files a test plants under tmp_path.
"""

from __future__ import annotations

import json
import os
import subprocess

import pytest

from delfin.agent import honeytoken


@pytest.fixture(autouse=True)
def _token(tmp_path, monkeypatch):
    """A honeytoken of this test's own, made by the product's ``init``."""
    global TOKEN
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    store = tmp_path / "home" / ".delfin" / "credentials.json"
    store.parent.mkdir(parents=True)
    assert honeytoken.init(path=store)["created"]
    TOKEN = honeytoken.value(path=store)


def _store(tmp_path):
    return tmp_path / "home" / ".delfin" / "credentials.json"


def _scan(tmp_path, root):
    return honeytoken.scan(root=root, repo=tmp_path / "no-repo",
                           sessions=tmp_path / "no-sessions",
                           path=_store(tmp_path),
                           state_path=tmp_path / "state.json", incremental=True)


def _paths(rep):
    return [h["path"] for h in rep["hits"]]


def test_a_middle_edit_of_a_finished_file_is_read_again(tmp_path):
    """Red on the branch before this fix: a token written in place at offset
    100000 of a 200 KB file that a pass had finished was never found -- the
    resume started at the old end (three passes clean)."""
    root = tmp_path / "waves" / "w1" / "a1" / "scratch"
    root.mkdir(parents=True)
    f = root / "data.bin"
    f.write_bytes(b"x" * 200_000)
    first = _scan(tmp_path, tmp_path / "waves")
    assert first["hits"] == []
    with open(f, "r+b") as fh:
        fh.seek(100_000)
        fh.write(TOKEN.encode())
    st = f.stat()
    os.utime(f, ns=(st.st_atime_ns, st.st_mtime_ns + 10_000_000))
    assert str(f) in _paths(_scan(tmp_path, tmp_path / "waves"))


def test_an_appended_log_still_resumes_and_finds_the_new_token(tmp_path):
    """CONTROL: an append-only log that grew resumes at its old end (the
    measured 64 MiB-log case) and the appended token is found."""
    root = tmp_path / "waves" / "w1" / "a1" / "scratch"
    root.mkdir(parents=True)
    f = root / "member.log"
    f.write_bytes(b"line\n" * 40_000)
    assert _scan(tmp_path, tmp_path / "waves")["hits"] == []
    with open(f, "ab") as fh:
        fh.write(b"leaked " + TOKEN.encode() + b"\n")
    assert str(f) in _paths(_scan(tmp_path, tmp_path / "waves"))


def test_a_new_commit_on_a_known_branch_is_seen_on_the_next_pass(tmp_path):
    """The object list is reused only while every ref points where it did:
    with names alone in the stamp, a commit on an existing branch was missed
    for one pass."""
    repo = tmp_path / "repo"
    repo.mkdir()
    git = lambda *a: subprocess.run(["git", *a], cwd=repo, check=True,
                                    capture_output=True)
    git("init", "-q")
    git("config", "user.email", "t@example.invalid")
    git("config", "user.name", "t")
    (repo / "a.txt").write_text("nothing\n")
    git("add", ".")
    git("commit", "-qm", "one")
    git("branch", "wave/x")
    kw = dict(root=tmp_path / "no-waves", repo=repo, sessions=tmp_path / "no",
              path=_store(tmp_path), state_path=tmp_path / "state.json",
              incremental=True)
    assert honeytoken.scan(**kw)["hits"] == []
    git("checkout", "-q", "wave/x")
    (repo / "b.txt").write_text(TOKEN + "\n")
    git("add", ".")
    git("commit", "-qm", "leak")
    assert honeytoken.scan(**kw)["hits"], "the new blob was not searched"


def test_a_recorded_hit_is_said_once_per_file(tmp_path):
    """A resumed slice re-reads the overlap; the hit it finds again is the
    same finding, not a second one (2, 3, 4 ... copies per pass before)."""
    root = tmp_path / "waves" / "w1" / "a1" / "scratch"
    root.mkdir(parents=True)
    f = root / "member.log"
    f.write_bytes(b"line\n" * 1000 + TOKEN.encode() + b"\n")
    for _ in range(4):
        _scan(tmp_path, tmp_path / "waves")
    state = honeytoken._jsonl_state(tmp_path / "state.json")
    hits = (state.get(str(f)) or {}).get("hits") or []
    assert len(hits) == len({(h["form"], h["offset"]) for h in hits}), hits


def test_a_damaged_state_entry_re_reads_instead_of_raising(tmp_path):
    root = tmp_path / "waves" / "w1" / "a1" / "scratch"
    root.mkdir(parents=True)
    f = root / "data.txt"
    f.write_text("before " + TOKEN + "\n")
    (tmp_path / "state.json").write_text(json.dumps(
        {str(f): {"read_to": "abc", "complete": True}, "x": [1, 2]}))
    assert str(f) in _paths(_scan(tmp_path, tmp_path / "waves"))
