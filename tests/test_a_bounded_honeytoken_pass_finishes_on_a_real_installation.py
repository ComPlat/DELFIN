"""A bounded honeytoken pass FINISHES on a tree shaped like a real one.

First review of #1085 (2026-12-06), reworked: each case below is one measured
defect in a pass that was bounded but could not complete, so the tick held the
swarm forever -- every incomplete slice holds, and a leak scan that never
finishes is a swarm that never starts a member. The cases are the reviewer's
own probes, and every one drives ``honeytoken.scan`` or ``guard.tick``, never
the helper a fix introduces:

* a slice that rewrites the whole state after every file, cache and all, never
  gets through a tree of many small files;
* a live log that is appended to between slices is re-read from byte 0, so a
  64 MiB log with a line appended per slice never completes;
* a TIME stop inside a git batch threw the batch's progress away, so every pass
  read the same first blobs;
* a blob large enough to be committed on a branch was read whole before the
  budget was charged;
* a file the pass could not READ answered as clean, so the pass said complete.

Nothing here reads the real HOME: every tree, store and state file is under
``tmp_path``, and the git repositories are made here.
"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

import pytest

from delfin.agent import honeytoken
from delfin.agent.swarm import guard, wave


# -- fixtures: the seams the product reads, all temporary -------------------

@pytest.fixture()
def store(tmp_path, monkeypatch):
    """The credential store under tmp_path, through the seam the CLI reads."""
    p = tmp_path / "store" / "credential-store.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    from delfin.agent import credentials
    monkeypatch.setattr(credentials, "_DEFAULT_PATH", p)
    return p


@pytest.fixture()
def waves(tmp_path, monkeypatch):
    """A waves root under tmp_path the product reads through ``wave.root``."""
    root = tmp_path / "waves"
    root.mkdir()
    cfg = dict(wave._DEFAULTS, waves_root=str(root), min_available_gb=0,
               max_load_per_core=1e9,
               slice=f"delfin-test-{os.getpid()}.slice")
    monkeypatch.setattr(wave, "settings", lambda: dict(cfg))
    return root


def _scan(waves: Path, store: Path, tmp_path: Path, **kw):
    return honeytoken.scan(root=waves, repo=None,
                           sessions=tmp_path / "no-sessions",
                           path=store, state_path=tmp_path / "scan-state.json",
                           **kw)


def _log(waves: Path, run: str, body: bytes) -> Path:
    """One member log of a run, with the ``state.json`` a run carries."""
    d = waves / run
    d.mkdir(parents=True, exist_ok=True)
    (d / "state.json").write_text(json.dumps({"run": run, "agents": {}}))
    p = d / "member.log"
    p.write_bytes(body)
    return p


FILLER = b"2026-12-06T00:00:00Z member w1 turn: nothing to report\n"


def _git(repo: Path, *args: str, env: dict | None = None):
    return subprocess.run(["git", "-C", str(repo), *args], check=True,
                          capture_output=True, text=True, env=env)


def _repo(repo: Path) -> dict:
    """A repository on a ``wave/*`` branch, with a clean environment."""
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t",
           "GIT_CONFIG_NOSYSTEM": "1", "HOME": str(repo.parent)}
    repo.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "init", "-q", "-b", "main", str(repo)], check=True,
                   env=env)
    return env


# -- 1. many files plus a production-sized state complete in few slices -----

def test_many_small_files_complete_inside_the_ticks_slice(store, waves,
                                                          tmp_path,
                                                          monkeypatch):
    """A 2 000-file tree with a 62 000-SHA cache, in bounded slices: it ENDS.

    RED on the base for this reason: ``scan`` checkpointed the ENTIRE state
    after every file, unchanged or not, so the per-file cost was the cache's
    size (~2.7 MB of JSON) times the number of files -- measured 2026-12-06,
    the tick's 20 s slice never completed this tree and coverage went backwards
    (unread 1175 -> 1303). Two measurements, both of the mechanism and neither
    of them the wall clock:

    * the STATE WRITES a slice takes: one per file before, a couple after;
    * that the pass reaches the end at all, in a bounded number of slices.

    A pass that never completes HOLDS THE SWARM FOREVER, which is why
    "finishes" is the safety property and not a nice-to-have.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store)
    # 2 000 x 2 KB files, the shape the reviewer measured, spread over runs.
    for i in range(2000):
        run = f"run{i // 100}"
        d = waves / run
        if not (d / "state.json").exists():
            d.mkdir(parents=True, exist_ok=True)
            (d / "state.json").write_text(json.dumps({"run": run, "agents": {}}))
        (d / f"log{i}.log").write_bytes(FILLER * (2048 // len(FILLER) + 1))
    # A production-sized blob cache: 62 000 SHAs under this token's digest.
    import hashlib
    digest = hashlib.sha256(token.encode()).hexdigest()
    sp = tmp_path / "scan-state.json"
    sp.write_text(json.dumps({"git_blobs": {
        digest: [f"{i:040x}" for i in range(62000)]}}))

    writes: list[int] = []
    real_write = honeytoken._jsonl_write

    def counting(path, state):
        writes.append(len(json.dumps(state)))
        return real_write(path, state)

    monkeypatch.setattr(honeytoken, "_jsonl_write", counting)
    # One slice of 512 KiB is ~250 of these files: the state must be written a
    # handful of times, not once per file.
    first = _scan(waves, store, tmp_path, max_bytes=512 << 10)
    assert first["complete"] is False, first       # the tree is 4 MiB
    assert first["bytes_read"] > 0, first
    assert len(writes) <= 5, (
        "one slice rewrote the whole state once per file", len(writes))
    monkeypatch.setattr(honeytoken, "_jsonl_write", real_write)

    for n in range(40):
        result = _scan(waves, store, tmp_path, max_bytes=512 << 10)
        assert result["bytes_read"] > 0, (
            f"slice {n} read nothing at all: a stall, not progress", result)
        if result["complete"]:
            break
    else:
        pytest.fail(f"the pass did not complete in 40 slices: {result['unread']}")
    assert result["complete"] is True, result
    assert not result["unread"], result["unread"]


def test_an_unchanged_tree_costs_almost_no_state_writes(store, waves,
                                                        tmp_path,
                                                        monkeypatch):
    """A pass over files it has already read writes the state at most once.

    RED on the base for this reason: the checkpoint ran after every file
    whatever had changed, so a second pass over 200 unchanged files wrote the
    whole state 200 times. A resumed slice of a big tree pays that every tick.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    for i in range(200):
        _log(waves, f"run{i // 50}", FILLER * 40)
        if i % 50 == 49:
            continue
    first = _scan(waves, store, tmp_path)
    assert first["complete"] is True, first
    writes: list[int] = []
    real = honeytoken._jsonl_write

    def counting(path, state):
        writes.append(len(json.dumps(state)))
        return real(path, state)

    monkeypatch.setattr(honeytoken, "_jsonl_write", counting)
    again = _scan(waves, store, tmp_path)
    assert again["complete"] is True, again
    assert again["bytes_read"] == 0, again["bytes_read"]
    assert len(writes) <= 2, (
        "an unchanged tree rewrote the state once per file", len(writes))


# -- 2. a log that is appended to between slices resumes -------------------

def test_a_log_appended_between_slices_resumes_instead_of_rereading(store,
                                                                    waves,
                                                                    tmp_path):
    """A 4 MiB log, 1 MiB slices, one line appended between slices: it ENDS.

    RED on the base for this reason: ``_resume_offset`` required the recorded
    mtime, and an append always changes it, so every slice re-read the log
    from byte 0 -- measured 2026-12-06 with 64 MiB / 16 MiB slices: 30
    slices, 480 MiB read, never complete. Here the whole tree is 4 MiB and the
    pass must read it once plus the appended lines.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    body = FILLER * ((4 << 20) // len(FILLER) + 1)
    log = _log(waves, "run0", body[:4 << 20])
    total = 0
    for n in range(20):
        result = _scan(waves, store, tmp_path, max_bytes=1 << 20)
        total += result["bytes_read"]
        assert result["bytes_read"] > 0, f"slice {n} stalled: {result}"
        if result["complete"]:
            break
        # The member is still writing: a line lands between the slices.
        with open(log, "ab") as fh:
            fh.write(b"2026-12-06T00:00:01Z member w1 turn: still working\n")
    else:
        pytest.fail(f"an appended log never completed: {total} bytes read")
    assert result["complete"] is True, result
    # The tree is 4 MiB; a pass that re-read it every slice would spend far
    # more than that finding out.
    assert total < 3 * (4 << 20), (
        "the pass re-read the log from the start every slice", total)


def test_a_rewrite_of_the_same_length_is_not_called_done(store, waves,
                                                         tmp_path):
    """CONTROL for the resume rule: an in-place rewrite IS re-read.

    The resume rests on hashes at the two ENDS of the resume point, which a
    rewrite of exactly the same length leaves intact. ``done`` therefore still
    needs the recorded mtime, and this case is what says so.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    log = _log(waves, "run0", FILLER * 40)
    assert _scan(waves, store, tmp_path)["complete"] is True
    # Same length, unchanged inode, different middle: the token sits there.
    token = honeytoken.value(path=store).encode()
    body = bytearray(log.read_bytes())
    body[100:100 + len(token)] = token
    log.write_bytes(bytes(body))
    assert len(body) == log.stat().st_size
    st = log.stat()
    os.utime(log, ns=(st.st_atime_ns, st.st_mtime_ns + 10 ** 9))
    again = _scan(waves, store, tmp_path)
    assert [h["form"] for h in again["hits"]], again


# -- 3. a time stop inside a git batch keeps its progress ------------------

def test_a_time_stop_inside_a_git_batch_keeps_the_blobs_it_read(store,
                                                                tmp_path):
    """The SHAs a time-stopped batch read are remembered; the rest are next.

    RED on the base for this reason: a TIME stop inside ``cat-file --batch``
    fell through to ``raise TimeoutError``, the caller dropped the batch's
    ``seen``, and three passes each read the SAME first hundred of three
    hundred blobs -- it never got past them. The stop is made deterministic
    here (the budget's clock runs out after the attempt has begun) so the case
    is about the ORDER of events and not about how fast this machine is.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store)              # a str, as the sweep takes
    repo = tmp_path / "repo"
    env = _repo(repo)
    for i in range(300):
        (repo / f"f{i}.txt").write_text(f"blob {i}\n")
    _git(repo, "add", ".", env=env)
    _git(repo, "commit", "-qm", "one", env=env)
    _git(repo, "branch", "wave/r/a", env=env)

    class _Clock:
        """A budget whose time runs out after *after* calls, and never by bytes.

        ``out_of_time`` is what the batch asks; answering True from the 120th
        call on puts the stop a few blobs IN -- the case a real 20 s slice
        hits, and the one the base lost the progress of. The count is calls and
        not seconds so the case is about the order of events, not about how
        fast this machine is.
        """

        def __init__(self, after: int) -> None:
            self.after = after
            self.calls = 0
            self.bytes_read = 0
            self.bytes_examined = 0

        def out_of_time(self) -> bool:
            self.calls += 1
            return self.calls >= self.after

        def left(self):
            return None

        def exhausted(self) -> bool:
            return self.out_of_time()

        def chunk_size(self) -> int:
            return honeytoken._CHUNK

    seen: set = set()
    first = honeytoken._git_object_hits(repo, ["wave/r/a"], token, seen,
                                        budget=_Clock(120))
    # A time stop is not an error: it is progress, and it says so.
    assert first["error"] == "", first["error"]
    assert first["incomplete"] is True, first
    read_first = set(seen)
    assert read_first, "a time-stopped batch kept none of the blobs it read"

    second = honeytoken._git_object_hits(repo, ["wave/r/a"], token, seen,
                                         budget=honeytoken._Budget(None, 60))
    assert second["error"] == "", second["error"]
    assert second["incomplete"] is False, second
    # The blobs the first pass read were NOT read again.
    assert not (set(second["read"]) & read_first), (
        "the second pass read blobs the first pass had already searched")
    # ...and together the two passes cover the whole branch.
    assert len(read_first | set(second["read"])) == len(seen) or seen
    assert second["blobs"] + len(read_first) >= 300, (
        second["blobs"], len(read_first))


# -- 4. a big blob is bounded in memory ------------------------------------

def test_a_blob_far_larger_than_the_slice_is_searched_a_chunk_at_a_time(store,
                                                                      tmp_path):
    """A budget smaller than a blob stops INSIDE it, charged as it goes.

    RED on the base for this reason: ``_read_exact(proc.stdout, size)`` read
    the whole blob into memory before the budget was charged, so a 512 MiB blob
    on a ``wave/*`` branch cost 512 MiB of RSS on a 64 MiB slice (measured
    2026-12-06). The claim here is the charge: with a 1 MiB budget, a 12 MiB
    blob must cost ~1 MiB of ``bytes_read`` and be left UNREAD -- not read whole
    and then noticed.

    The positive half is in the same case: given enough budget, the token 10 MiB
    into that blob IS found, so bounding the read did not cost the detection.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store)
    repo = tmp_path / "repo"
    env = _repo(repo)
    blob = bytearray(b"x" * (12 << 20))
    needle = token.encode()
    blob[10 << 20:10 << 20 + len(needle)] = needle
    (repo / "big.bin").write_bytes(bytes(blob))
    _git(repo, "add", ".", env=env)
    _git(repo, "commit", "-qm", "one", env=env)
    _git(repo, "branch", "wave/r/big", env=env)

    # Bounded: the read stops inside the blob and is charged as it goes.
    bounded = honeytoken._Budget(1 << 20, None)
    seen: set = set()
    first = honeytoken._git_object_hits(repo, ["wave/r/big"], token, seen,
                                        budget=bounded)
    assert first["error"] == "", first["error"]
    assert first["incomplete"] is True, first
    assert first["blobs"] == 0, ("the blob was counted as read", first["blobs"])
    assert bounded.bytes_read <= (1 << 20) + honeytoken._CHUNK, (
        "the whole blob was read before the budget was charged",
        bounded.bytes_read)

    # Enough budget: the token 10 MiB in is still found.
    seen = set()
    full = honeytoken._git_object_hits(repo, ["wave/r/big"], token, seen)
    assert full["error"] == "", full["error"]
    assert full["blobs"] == 1, full["blobs"]
    assert [h["form"] for h in full["hits"]] == ["plain"], full["hits"]


# -- 5. a file the pass cannot read is not clean ---------------------------

def test_a_file_the_pass_cannot_read_is_not_a_complete_pass(store, waves,
                                                            tmp_path):
    """A chmod-000 file holding the token cannot be called clean.

    RED on the base for this reason: ``_scan_file`` swallowed the ``OSError``
    and returned no hits, so the pass reported ``hits []`` and ``complete
    True`` for a file it never opened -- a leak in the one file it could not
    look at. Fail closed: the file is an ERROR and the pass is incomplete, so
    the tick holds.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    token = honeytoken.value(path=store)
    _log(waves, "run0", FILLER * 40)
    secret = waves / "run0" / "w0" / "scratch"
    secret.mkdir(parents=True)
    planted = secret / "planted.txt"
    planted.write_text(token)
    planted.chmod(0o000)
    try:
        if _readable(planted):
            pytest.skip("this filesystem ignores mode 000 (not a host claim)")
        result = _scan(waves, store, tmp_path)
    finally:
        planted.chmod(0o600)
    assert result["hits"] == [], result["hits"]
    assert result["complete"] is False, result
    assert result["unread"], result["unread"]
    assert any(str(planted) in k for k in result["errors"]), result["errors"]
    text = honeytoken.report(result)
    assert "NOT SEARCHED" in text, text


def _readable(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            fh.read(1)
        return True
    except OSError:
        return False


# -- 6. the guard announces a many-slice pass once, not per slice ---------

def test_a_many_slice_pass_is_announced_once_and_a_stall_every_tick(
        store, waves, tmp_path, monkeypatch):
    """The hold is announced when the pass begins; a stalled slice every time.

    RED on the base for this reason: ``_honeytoken`` raised an attention item
    on EVERY incomplete slice -- 43 notifications for one 21.5 GB first pass
    (measured 2026-12-06) -- which teaches a person to ignore the one that
    matters. A slice that read NOTHING is a stall and is still said every
    tick, because it will not clear itself.
    """
    assert honeytoken.init(path=store, force=True)["created"]
    for i in range(4):
        _log(waves, f"run{i}", FILLER * 3000)
    monkeypatch.setattr(honeytoken, "_waves_root", lambda: waves)
    monkeypatch.setattr(honeytoken, "_sessions_dir", lambda: tmp_path / "no")
    monkeypatch.setattr(honeytoken, "_record_path",
                        lambda: store.with_name("honeytoken.json"))
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: cmd)
    monkeypatch.setattr(wave, "_refuse_on_a_login_node", lambda: None)
    monkeypatch.setattr(
        guard, "_limits",
        lambda: dict(guard._GUARD_DEFAULTS, honeytoken_interval_s=0.0,
                     honeytoken_slice_bytes=4096, honeytoken_slice_s=45.0))
    noted: list = []
    monkeypatch.setattr(guard, "_attention",
                        lambda *a, **k: noted.append((a, k)))
    # The first slice begins the pass: it is announced.
    first = (guard.tick(start_tasks=False).get("honeytoken") or {})
    assert first.get("complete") is False, first
    assert len(noted) == 1, ("the slice that began the pass was not announced",
                             noted)
    # The next slice continues it: silent.
    second = (guard.tick(start_tasks=False).get("honeytoken") or {})
    assert second.get("complete") is False, second
    assert second.get("resumed") is True, second
    assert len(noted) == 1, ("a continuing slice announced the hold again",
                             noted)
    # A slice that reads NOTHING is a stall, and is said.
    monkeypatch.setattr(honeytoken, "scan",
                        lambda **k: {"token": True, "hits": [], "searched": {},
                                     "errors": {}, "complete": False,
                                     "unread": {"member-log": 3},
                                     "bytes_read": 0, "stopped": "",
                                     "resumed": True})
    guard.tick(start_tasks=False)
    assert len(noted) == 2, ("a stalled slice was not announced", noted)
