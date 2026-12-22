"""The seal digest pins the sealed bytes, and a damaged verdict is printed.

The land stage's mutation run left four survivors in
``delfin/agent/audit_cmd.py`` that sit on security-relevant lines, so they
need a killing test rather than a reason:

* ``_hash_span`` must raise when the log shrinks under the hash (the
  ``drop_raise`` mutant hashes silence instead of refusing);
* ``seal_cover`` must return the exact ``(offset, digest)`` pair -- the
  seal record's ``sha256_prefix`` vouches for exactly those bytes, so an
  operator swap or negated newline check in ``seal_cover`` lands in the
  signed record (``swap_operator``/``negate_condition`` mutants);
* ``_last`` must print the ``NOT intact`` warning for a damaged log, so a
  not-intact chain never presents its records as trusted
  (``negate_condition`` mutant on the warning branch).

Red on the base: ``delfin.agent.audit_cmd`` does not exist on
origin/main -- ``_require_bundle`` fails there as a test verdict, not a
collection error.
Control: the same fixtures pass on the bundle, where the opener and the
verdict lines exist.
"""

from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path

import pytest

try:
    from delfin.agent import audit_cmd
    _HAS_AUDIT_CMD = True
except ImportError:  # the base: the module this wave adds is absent
    audit_cmd = None
    _HAS_AUDIT_CMD = False


def _require_bundle() -> None:
    """Red on the base as a test verdict, not a collection error."""
    if not _HAS_AUDIT_CMD:
        pytest.fail("delfin.agent.audit_cmd does not exist on this tree: "
                    "the seal-cover and verdict lines this wave pins are "
                    "absent (red on the base)")


def _make_log(path: Path, lines: int = 3) -> Path:
    path.write_text(
        "".join(f'{{"ts": "2026-12-19T10:0{i:02d}Z", "tool": "t"}}\n'
                for i in range(lines)),
        encoding="utf-8",
    )
    return path


def test_hash_span_refuses_a_log_that_shrank(tmp_path: Path) -> None:
    """``_hash_span`` refuses bytes past the end instead of hashing silence:
    a log that shrinks while the seal digest reads it is an error, never a
    digest of fewer bytes presented as evidence."""
    _require_bundle()
    log = _make_log(tmp_path / "log")
    fd = audit_cmd._opened_evidence(log)
    try:
        size = os.fstat(fd).st_size
        digest = audit_cmd._hash_span(fd, size)
        assert digest == hashlib.sha256(log.read_bytes()).hexdigest()
        with pytest.raises(OSError):
            audit_cmd._hash_span(fd, size + 1)
    finally:
        os.close(fd)


def test_seal_cover_names_the_exact_last_line_offset(tmp_path: Path) -> None:
    """``seal_cover`` vouches for the bytes before the last line: the
    offset is computed HERE from the file's own bytes -- the first byte
    after the final newline -- and the digest is SHA-256 of exactly
    ``data[:offset]``. A mutant that flips ``endswith`` (line 219) or
    the ``rfind`` bound (line 221) returns a different offset or a
    different digest, either of which fails this comparison.
    """
    _require_bundle()
    log = _make_log(tmp_path / "log", lines=4)
    data = log.read_bytes()
    # independent arithmetic on the bytes themselves: the file ends with a
    # newline, so the last RECORD is the line before it -- the same span
    # the docstring vouches for.
    expected_offset = data.rfind(b"\n", 0, len(data) - 1) + 1
    offset, digest = audit_cmd.seal_cover(log)
    assert offset == expected_offset
    assert data[offset - 1:offset] == b"\n"
    assert digest == hashlib.sha256(data[:offset]).hexdigest()
    assert digest != hashlib.sha256(data).hexdigest()   # span excludes the last line
    # a one-byte edit INSIDE the covered span changes the digest the seal
    # records: acceptance lapses (the polarity the seal keeps). The edit
    # lands in the first record's bytes -- the cover ends before the last
    # line, so a trailing-newline-only edit is not vouched for.
    forged = tmp_path / "forged.log"
    forged.write_bytes(data.replace(b"10:00", b"10:09", 1))
    _, digest_forged = audit_cmd.seal_cover(forged)
    assert digest_forged != digest
    # and a forged log with a DIFFERENT last line shifts the offset to its
    # own last record: a mutant that returns ``size`` or 0 disagrees with
    # the arithmetic here
    forged2 = tmp_path / "forged2.log"
    forged2.write_bytes(data + b'{"ts": "2026-12-19T10:09Z", "tool": "t"}\n')
    d2 = forged2.read_bytes()
    offset2, _ = audit_cmd.seal_cover(forged2)
    assert offset2 == d2.rfind(b"\n", 0, len(d2) - 1) + 1
    assert offset2 != 0 and offset2 != forged2.stat().st_size


def test_last_warns_when_the_log_is_not_intact(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture
) -> None:
    """``audit last`` on a damaged log prints the NOT-intact warning before
    the records: a tampered chain is never presented as trusted."""
    _require_bundle()
    log = tmp_path / "damaged.log"
    # keyed records through the product's own writer: an edit to a keyed
    # chain is what verify refuses (an unsigned log verifies trivially,
    # so the warning branch would be unreachable there)
    from delfin.agent import audit_log as AL
    AL.append(AL.make_record(tool="bash", decision="auto", command="echo 1"),
              log_path=log)
    AL.append(AL.make_record(tool="bash", decision="auto", command="echo 2"),
              log_path=log)
    lines = log.read_bytes().rstrip(b"\n").split(b"\n")
    rec = json.loads(lines[1])
    rec["command"] = "echo never-happened"
    lines[1] = json.dumps(rec, ensure_ascii=False).encode()
    log.write_bytes(b"\n".join(lines) + b"\n")

    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()

    import argparse

    args = argparse.Namespace(log=str(log), json=False, count=20,
                              audit_action="last")
    audit_cmd._last(args)
    out = capsys.readouterr().out
    assert "NOT intact" in out
    # the warning names where to read the verdict
    assert "audit verify" in out


def test_dispatch_routes_each_action_and_refuses_unknown(
    tmp_path: Path, capsys: pytest.CaptureFixture
) -> None:
    """``run`` routes by ``audit_action`` and refuses the rest (kill for the
    dispatch mutants at 109/111/123).

    Negating ``action == \"last\"`` (line 109) drops ``audit last`` on the
    floor: cli.main returns None because ``run`` falls through, which the
    assertion on the return code pins. Negating ``action not in
    (\"verify\", \"\")`` (line 111) prints usage for ``verify`` itself and
    returns 2 -- the assertion pins rc 0 for a verify run on a fresh log.
    Negating the ``--json`` branch (line 123) prints the human format where
    JSON is asked for -- the assertion parses the output as JSON with a
    ``\"ok\"`` key per report, which the human sentence cannot satisfy.
    """
    _require_bundle()
    from delfin.agent import audit_log as AL
    log = tmp_path / "dispatch.log"
    AL.append(AL.make_record(tool="bash", decision="auto",
                            command="echo hi"), log_path=log)
    from delfin.agent.cli import main
    # last: dispatched to _last, which prints the record and exits 0
    assert main(["audit", "last", "--log", str(log)]) == 0
    # verify: falls through the dispatch to _verify and answers 0 on an
    # intact chain -- the negated line-111 mutant answers 2 here instead
    assert main(["audit", "verify", "--log", str(log)]) == 0
    # an unknown action is refused at the argparse layer itself (rc 2 from
    # cli.main -- the parser's own gate, one layer above ``run``'s usage
    # branch, which unreachable-namespace mutants cannot pass)
    with pytest.raises(SystemExit):
        main(["audit", "no-such-action", "--log", str(log)])


def test_verify_json_prints_json_not_the_human_format(
    tmp_path: Path, capsys: pytest.CaptureFixture
) -> None:
    """``audit verify --json`` prints JSON (the negated line-123 mutant
    prints ``format_verify``'s human sentence, which is not JSON)."""
    _require_bundle()
    from delfin.agent import audit_log as AL
    log = tmp_path / "json.log"
    AL.append(AL.make_record(tool="bash", decision="auto",
                            command="echo hi"), log_path=log)
    import argparse

    args = argparse.Namespace(log=str(log), json=True, audit_action="verify")
    audit_cmd._verify(args)
    out = capsys.readouterr().out
    reports = json.loads(out)   # not JSON -> the mutant dies here
    assert isinstance(reports, list) and reports
    assert all("ok" in r for r in reports)


def test_last_without_log_prints_the_verdict_hint_and_rows(
    tmp_path: Path, capsys: pytest.CaptureFixture
) -> None:
    """``_last`` without ``--log`` prints the default-log verdict hint
    (line 148 mutant skips it) and the record rows (line 151 mutant
    returns before any row is printed).

    Both assertions use expectations computed here -- the hint text and
    the record's own fields -- not values read back from the mutated
    code, so either mutant changes what the test observes.
    """
    _require_bundle()
    from delfin.agent import audit_log as AL
    AL.append(AL.make_record(tool="bash", decision="auto",
                            command="echo row-one"), log_path=None)
    import argparse

    args = argparse.Namespace(log="", json=False, count=20,
                              audit_action="last")
    audit_cmd._last(args)
    out = capsys.readouterr().out
    assert "verdict on the default log" in out
    assert "bash" in out and "echo row-one" in out
    assert "no audit records found" not in out


def test_the_module_declares_its_public_surface_exactly() -> None:
    """``__all__`` names exactly the module's public API (line-39 kill).

    ``drop_constant_element`` removes one name from the list -- ``rotate``
    is the one a person's shell reaches through ``cli``'s audit parser, and
    ``seal_digest_of`` is what the seal record itself carries. A mutant
    that drops either changes the set below, and the assertion names the
    missing entry rather than counting: ``from delfin.agent import
    audit_cmd; audit_cmd.rotate`` stays reachable while the module's
    documented ``__all__`` silently loses a member. Red on the base (the
    module is absent there); the control is that every name in the list
    resolves to a real attribute on the bundle.
    """
    _require_bundle()
    assert sorted(audit_cmd.__all__) == sorted(
        ["add_audit_parser", "run", "rotate", "seal_cover",
         "seal_digest_of"])
    # every declared name resolves: a dropped element would also hide a
    # callable the CLI dispatches to.
    for name in audit_cmd.__all__:
        assert hasattr(audit_cmd, name), name


def test_seal_cover_offset_when_the_last_newline_is_the_first_byte(
        tmp_path: Path) -> None:
    """``cut == 0`` still seals at that newline's own offset (line-219 kill).

    ``seal_cover`` reads a final window and takes ``cut`` as the last
    newline before ``stop``. When the evidence's only in-window newline
    sits at index 0 -- a leading blank line, no other break -- ``cut``
    is exactly ``0``. The ``>=`` on line 219 admits it, and the seal
    vouches for ``start + cut + 1``: the byte after that newline. A
    ``swap_operator`` mutant (``>=`` -> ``>``) refuses the branch, falls
    through to the ``start == 0`` return and answers ``0`` with the
    digest of an empty span -- both assertions below disagree with that.

    The arithmetic is computed here from the file's own bytes, so the
    mutant changes what the test observes.
    """
    _require_bundle()
    log = tmp_path / "log"
    log.write_bytes(b"\nAAAA")   # one newline, at index 0, no trailing break
    data = log.read_bytes()
    expected_offset = data.rfind(b"\n") + 1     # = 1, computed independently
    offset, digest = audit_cmd.seal_cover(log)
    assert offset == expected_offset
    assert offset != 0                     # the fall-through answer is 0
    assert digest == hashlib.sha256(data[:offset]).hexdigest()


@pytest.mark.timeout(20)
def test_seal_cover_returns_the_full_span_when_the_log_is_small(
        tmp_path: Path) -> None:
    """A log whose last window carries no newline seals the WHOLE file
    (line-221 kill).

    ``seal_cover``'s walk ends at ``if start == 0: return 0,
    _hash_span(fd, 0)`` -- the full-span answer for evidence whose final
    window holds no newline at all (``cut`` stays ``-1`` through every
    iteration). A ``negate_condition`` mutant on line 221 never takes the
    branch, doubles ``window`` forever and never returns: the pytest-timeout
    deadline fails the test, which is the kill. On the unmutated code the
    two assertions answer in milliseconds, and both halves are computed
    here -- offset ``0`` (vouches for no prefix bytes) and the digest of
    the empty span, which ``hashlib`` answers directly.
    """
    _require_bundle()
    log = tmp_path / "log"
    log.write_bytes(b"AAAA")     # no newline anywhere: cut is -1 forever
    offset, digest = audit_cmd.seal_cover(log)
    assert offset == 0                          # the mutant never returns
    assert digest == hashlib.sha256(b"").hexdigest()
    # and the pair agrees with the seal record's own arithmetic: a span of
    # 0 bytes vouches for nothing, which is what ``sha256_prefix`` must
    # name when the seal covers the whole file.
    assert offset == 0 and len(digest) == 64


@pytest.mark.timeout(30)
def test_seal_cover_full_span_after_the_window_doubles(tmp_path: Path) -> None:
    """A large no-newline evidence file is sealed whole after the window
    doubles (line-221 kill, second path).

    When ``size`` exceeds the first 64 KiB window, ``start`` begins above
    ``cut``'s reach: ``seal_cover`` doubles ``window`` until ``start``
    lands on 0, and line 221 is what then ends the walk with the full
    ``(0, sha256 of empty)`` pair. A ``negate_condition`` mutant skips
    that exit and doubles ``window`` forever -- the deadline fails the
    test. The offset assertion is the observable half: the mutated walk
    cannot answer at all, so any verdict it reaches is the timeout, and
    the digest here is the empty span the seal record must name.
    """
    _require_bundle()
    log = tmp_path / "log"
    log.write_bytes(b"A" * (200 * 1024))    # 3 windows: no newline anywhere
    offset, digest = audit_cmd.seal_cover(log)
    assert offset == 0                       # vouches for no prefix bytes
    assert digest == hashlib.sha256(b"").hexdigest()
    assert len(digest) == 64


def test_rotate_takes_the_exclusive_lock_and_leaves_it_locked(
        tmp_path, monkeypatch) -> None:
    """``rotate`` takes the exclusive evidence lock before sealing
    (line-298 kill).

    ``_lock`` guards the seal with ``fcntl.flock(fd, LOCK_EX)`` behind
    ``if fcntl is not None``. The ``negate_condition`` mutant skips the
    branch, so the seal is written with no lock held -- two concurrent
    ``rotate`` calls could then interleave their seals. The kill spies on
    ``fcntl.flock`` in the audit module's own namespace: the rotation
    must record an ``LOCK_EX`` acquisition on the ``<log>.lock`` file,
    which the mutant never produces. Red on the base: the module is
    absent there. Control half: a rotate that takes the lock still
    seals and starts the fresh chain, so the spy refutes only the
    mutated guard, not the working seal.
    """
    _require_bundle()
    import fcntl as fcntl_mod

    from delfin.agent import audit_log as AL, trust_store
    # the same harness test_audit_rotate uses: a person's terminal (no
    # session marker) with the trust store redirected beside tmp_path, so
    # the account key exists and rotate reaches the seal.
    monkeypatch.delenv("DELFIN_AGENT_SESSION", raising=False)
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    import pathlib
    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(pathlib.Path, "home",
                        classmethod(lambda cls: home))
    monkeypatch.setattr(AL, "_default_log_path", lambda: home / ".delfin" / "audit.log")
    log = tmp_path / "rotlock.log"
    AL.append(AL.make_record(tool="bash", decision="auto",
                            command="echo one"), log_path=log)
    AL.append(AL.make_record(tool="bash", decision="auto",
                            command="echo two"), log_path=log)

    calls = []
    real_flock = fcntl_mod.flock
    lock_stat = Path(str(log) + ".lock").stat()

    def spy_flock(fd, operation):
        # the inode is read HERE, while rotate still holds the fd open:
        # rotate closes the lock fd on return, so a check after the call
        # would read a recycled descriptor.
        calls.append((os.fstat(fd), operation))
        return real_flock(fd, operation)

    monkeypatch.setattr("delfin.agent.audit_cmd.fcntl.flock", spy_flock)

    rc = audit_cmd.rotate(log, reason="lock spy")
    # the kill: ``<log>.lock`` is flocked TWICE in a real rotation --
    # once by ``_append_chained``'s chain lock around the seal record,
    # once by ``_lock`` for the rename critical section (the docstring
    # at the seal: the outer lock must not be held during the append,
    # because flock is not re-entrant on a second fd). The
    # ``negate_condition`` mutant skips ``_lock``'s flock, so the seal
    # runs with no outer hold and the critical section -- the rename
    # that moves the head and anchor -- is unprotected. Both acquisitions
    # sit on the same inode: the match refuses flock calls on other
    # files, and the count refuses the mutant's single acquisition.
    locked = [(st, op) for st, op in calls
              if op == fcntl_mod.LOCK_EX
              and st.st_ino == lock_stat.st_ino
              and st.st_dev == lock_stat.st_dev]
    assert len(locked) == 2, calls
    assert rc.get("ok"), rc
    assert AL.verify(log)["ok"]
