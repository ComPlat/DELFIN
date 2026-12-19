"""A large audit chain is still verified at start, in bounded time.

Input: a synthetic audit log of ~40 MB, written under a temporary ``HOME``
through the log's own writer (``audit_log.append``), with the trust store
redirected beside it. Nothing here touches the real ``~/.delfin``: the HOME
is ``tmp_path``'s and every sink is redirected the way
``tests/conftest.py`` redirects them for the rest of the suite.

Output: what ``audit_log.verify`` says -- the full read and the bounded one
-- and what ``security_posture`` reports as the audit layer for the same
log, because the layer is what a start actually reads.

Why this test exists. A week's log on a busy host measured 38 MB, and a full
verify of it 0.9 s (2026-12-08). A posture probe must not parse a week of
records on every unattended start, so the probe refused to read a log over
4 MB and reported the chain as UNVERIFIED -- every scheduled and headless
start on that host carried a DEGRADED audit layer, and the one check that
shows an edited line was the check that stopped running.

What is pinned here:

* a ~40 MB chain verifies in bounded time from the writer's last signed
  checkpoint, and the bound is measured and asserted, not just printed;
* the bounded read does not read the prefix: the bytes it touches are a
  small fraction of the log (the number is asserted against the file size);
* a record altered AFTER the last checkpoint is found by the bounded check
  (it is in the bytes that check reads), and reported by line number;
* a record altered BEFORE the last checkpoint is NOT found by the bounded
  check, and the report says so honestly ("verified from the signed
  checkpoint ... the N bytes before it only as far as the checkpoint's
  signature covers them") instead of claiming the chain is intact -- and
  the full verify does find it, which is the difference between the two;
* a truncated tail is found by both;
* a checkpoint that cannot be trusted (missing, unsigned, tampered) makes
  the bounded verify UNVERIFIED, never OK -- fail closed.

The population is synthetic logs written by this module's own writer: the
checkpoint is the writer's, so a hand-assembled log would measure a reader
against a shape the product does not produce.
"""

from __future__ import annotations


import time
from datetime import datetime, timezone
from pathlib import Path

import pytest

from delfin.agent import audit_log as AL

MARKER = "DELFIN_AGENT_SESSION"

#: The log this test builds, in bytes. The measured real log was 38 MB; the
#: same rounded up, so the check is made at the size it was reported at.
BIG = 40_000_000

#: A log just over one checkpoint window (``AL.CHECKPOINT_BYTES`` = 4 MB): it
#: carries a signed checkpoint and a tail after it, which is the STRUCTURE the
#: other tests in this file assert. They do not assert the size -- only the
#: headline test does -- and building 40 MB for each of them took ~44 s each
#: (measured 2026-12-09: nine tests, 361 s), which put this file over the
#: land duty's 300 s mutant limit. The claim is about what the reader reads,
#: and it reads the tail, not the file's length.
STRUCTURE = 5_500_000

#: What a bounded verify of a log this size may take. The full read of the
#: same log is measured in the test and printed; this bound is ~200x under
#: it on the machine the change was measured on, and it is a WALL bound on
#: purpose -- the claim is "a start can afford this", not "this exact
#: number of milliseconds".
BOUNDED_S = 0.30


@pytest.fixture(autouse=True)
def store(tmp_path, monkeypatch):
    """A private trust store and no agent-session marker: the writer and the
    verifier both need the account key, and a test process that looks like
    an agent session gets none."""
    monkeypatch.delenv(MARKER, raising=False)
    from delfin.agent import trust_store
    monkeypatch.setattr(trust_store, "store_dir",
                        lambda: tmp_path / "trust_store")
    trust_store.forget_cached_keys()
    yield tmp_path / "trust_store"
    trust_store.forget_cached_keys()


def _ts() -> str:
    """A timestamp in the current ISO week (the log rotates by week)."""
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _big_log(tmp_path, *, size: int = BIG) -> Path:
    """~``size`` bytes of real records, through the log's own writer.

    Written by ``AL.append`` so every line is a real chain link with its
    ``mac``, and the writer records its checkpoints as it goes: a log built
    by string concatenation would not have them and would measure nothing
    about the product.
    """
    path = tmp_path / "state" / "audit.log"
    path.parent.mkdir(parents=True, exist_ok=True)
    i = 0
    # Big records on purpose: the log reaches ``size`` in a few hundred
    # appends rather than thousands. What is being measured is the reader
    # (which reads bytes), and the writer's per-append work is the same
    # either way.
    #
    # The filler goes in ``extra``, not in ``command``: ``make_record`` caps
    # ``command`` at 500 characters (``command[:500]``), so a 20 kB command
    # filler produced ~700-byte records -- 7,880 appends and 4.7 s to reach
    # 5.5 MB, measured 2026-12-09. ``extra`` is merged untrimmed (272 appends,
    # 0.22 s for the same bytes). That 21x is what put this file over the
    # land duty's 300 s mutant limit.
    filler = "x" * 20_000
    # ``size`` + one record: the writer checkpoints on a byte threshold, so a
    # log can end exactly ON a checkpoint. That case is tested on purpose
    # below; here the log carries a tail, which is what a live log has.
    #
    # The loop is bounded: a mutant that stops the writer from growing the file
    # would otherwise spin here until the harness killed it, and a killed run
    # reports no verdict at all -- one hang hid every mutant after it
    # (measured 2026-12-09). At 20 kB a record, 5,000 appends is 100 MB: an
    # order of magnitude above ``size``, and unreachable unless the writer
    # stopped writing.
    appends = 0
    while not path.exists() or path.stat().st_size <= size:
        appends += 1
        assert appends <= 5_000, (
            f"the log stopped growing at {path.stat().st_size if path.exists() else 0} "
            f"bytes after {appends} appends, wanted more than {size}: the "
            "writer is not appending, so nothing about the reader can be "
            "measured here")
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo record {i}",
                                 extra={"output": filler}),
                  log_path=path)
        i += 1
    return path


def _lines(data: bytes) -> int:
    """How many lines ``data`` holds (bytes in, a count out)."""
    return data.rstrip(b"\n").count(b"\n") + 1


def _bytes(path: Path) -> list[bytes]:
    return path.read_bytes().rstrip(b"\n").split(b"\n")


def _tamper(path: Path, index: int) -> None:
    """Change one record's content in place, leaving every byte length.

    In place and same length on purpose: what is under test is whether the
    checkpoint's coverage hides the edit, and a rewrite that changes the
    file's size would be caught by the head/anchor check instead, measuring
    that check rather than this one. The bytes edited are inside the
    record's command, so its ``mac`` no longer matches while the chain
    (hashes of the PREVIOUS line) still lines up -- exactly the edit a
    process without the account key cannot re-sign.
    """
    data = path.read_bytes()
    lines = data.split(b"\n")
    target = b"echo record"
    at = lines[index].find(target)
    assert at > 0, f"line {index} carries no command to edit: {lines[index][:80]!r}"
    lines[index] = (lines[index][:at] + b"ECHO record"
                    + lines[index][at + len(target):])
    assert len(lines[index]) == len(data.split(b"\n")[index])
    path.write_bytes(b"\n".join(lines))


def _checkpoint_index(path: Path) -> int:
    """The line index the writer's last checkpoint vouches for."""
    record, why = AL._read_checkpoint(path)
    assert why == "" and record is not None, (why, record)
    size = int(record["size"])
    data = path.read_bytes()[:size]
    return data.rstrip(b"\n").count(b"\n")


# ---------------------------------------------------------------------------
# The bound
# ---------------------------------------------------------------------------

def test_a_40_mb_chain_verifies_in_bounded_time_and_the_read_is_bounded(
        tmp_path, monkeypatch):
    """The headline: a start can verify a big chain again.

    The failing input on the base: there is no ``bounded`` argument, so a
    caller has only the full read -- 0.9 s on the 38 MB log that was
    measured -- and ``security_posture`` therefore refuses to run it at all
    over 4 MB and reports UNVERIFIED.
    """
    log = _big_log(tmp_path)
    size = log.stat().st_size
    assert size >= BIG, f"the log is {size} bytes, wanted {BIG}"

    t0 = time.monotonic()
    report = AL.verify(log, bounded=True)
    took = time.monotonic() - t0

    assert report["ok"], report["problems"]
    assert report["verified_from"] > 0, (
        "the bounded verify read the whole log: there is no checkpoint to "
        "start from, so it is not bounded")
    assert report["bytes_checked"] < size // 4, (
        f"the bounded verify read {report['bytes_checked']} of {size} bytes")
    assert took < BOUNDED_S, (
        f"bounded verify of a {size}-byte chain took {took:.3f}s, "
        f"bound {BOUNDED_S}s")

    # The full read is the control: it is what a start cannot afford, and
    # it must still be available and still be the whole answer.
    t0 = time.monotonic()
    full = AL.verify(log)
    full_s = time.monotonic() - t0
    assert full["ok"], full["problems"]
    assert full["bytes_checked"] == size
    # Every record of the log is accounted for: what the bounded read skipped
    # (``verified_from`` bytes) plus what it read. The checkpoint's own line
    # falls in the skipped range and is still verified -- against its signed
    # hash at the checkpoint's offset -- which is why the bytes-checked figure
    # is asserted above and separately from the records.
    skipped = _lines(log.read_bytes()[:report["verified_from"]])
    assert skipped >= 1, "the bounded read skipped no records at all"
    assert full["records"] == report["records"] + skipped, (
        f"the full read saw {full['records']} records; the bounded one read "
        f"{report['records']} and skipped {skipped}")
    print(f"\nlog {size} bytes; bounded {took * 1000:.0f} ms reading "
          f"{report['bytes_checked']} bytes; full {full_s * 1000:.0f} ms "
          f"reading {size} bytes")


def test_the_posture_probe_verifies_a_big_chain_instead_of_refusing_to_read_it(
        tmp_path, monkeypatch):
    """What a start reads: the layer, not the report.

    The failing input on the base: ``_audit_log`` returns DEGRADED
    "the chain is UNVERIFIED -- not read" for anything over
    ``_CHAIN_SCAN_LIMIT``, which is every log a busy host produces in a
    week. The healthy-path control is the small log in the other file
    (test_a_foundation_fail_open_refuses_and_the_healthy_path_still_holds).
    """
    from delfin.agent import security_posture

    log = _big_log(tmp_path, size=STRUCTURE)
    assert log.stat().st_size > security_posture._CHAIN_SCAN_LIMIT
    monkeypatch.setattr(AL, "_default_log_path", lambda: log)
    monkeypatch.setattr(AL.os, "access", lambda p, mode: True)

    layers = security_posture.posture(None, unattended=True)
    audit = next(x for x in layers if getattr(x, "key") == "audit_log")
    assert audit.state == security_posture.DEGRADED, (audit.state, audit.detail)
    assert "UNVERIFIED -- not read" not in audit.detail, audit.detail
    assert "since the checkpoint at byte" in audit.detail, audit.detail
    assert "verified" in audit.detail, audit.detail
    # A chain that was verified must not refuse the start on its own.
    assert security_posture.missing_required(layers) == [], (
        "a verified chain refused an unattended start: "
        f"{[(getattr(x, 'key'), x.state) for x in layers]}")


# ---------------------------------------------------------------------------
# What it finds, and what it honestly does not
# ---------------------------------------------------------------------------

def test_a_record_altered_after_the_checkpoint_is_found_by_the_bounded_verify(
        tmp_path):
    """The bytes after the checkpoint are checked, and so is the checkpoint's
    own line.

    Which detector fires depends on where the log ends relative to the last
    checkpoint, and both are the bounded verify working:

    * a log whose tail runs past its checkpoint finds the edit as ``mac`` --
      the record's signature no longer matches, in the bytes after the
      checkpoint;
    * a log that ends ON its checkpoint has no such tail. There the edit is
      found by the checkpoint's own cross-check (``checkpoint``): the line
      the checkpoint recorded no longer hashes to what it signed. Measured
      earlier in this file's history: without that cross-check, an in-place
      edit of that line passed, because the bounded read hashes nothing
      before ``verified_from``.

    Asserting BOTH keeps the cross-check from being simplified away: the
    second detector only fires on the boundary case, which no other test
    here reaches.
    """
    log = _big_log(tmp_path, size=STRUCTURE)
    lines = _bytes(log)
    _tamper(log, len(lines) - 1)        # the last line: after the checkpoint

    report = AL.verify(log, bounded=True)
    assert not report["ok"], "an edited last record passed the bounded verify"
    kinds = {p["kind"] for p in report["problems"]}
    assert kinds & {"mac", "chain", "unkeyed", "checkpoint"}, report["problems"]


def test_a_record_altered_before_the_checkpoint_is_reported_honestly(
        tmp_path):
    """The bounded check must not claim a chain it did not read.

    Two claims, and the difference between them is the whole honesty of
    this feature:

    * the bounded verify does not find it -- it does not read those bytes,
      and pretending otherwise would be a test asserting a fix that is not
      there;
    * the report SAYS so, in ``verified_from`` and a note, so a caller that
      repeats the verdict cannot report "the chain is intact" over it;
    * the full verify does find it, which is what "a full verify stays
      available" has to mean.
    """
    log = _big_log(tmp_path, size=STRUCTURE)
    cut = _checkpoint_index(log)
    assert cut > 2, "the log is too short to have bytes before the checkpoint"
    _tamper(log, 0)                     # the first record: before it

    bounded = AL.verify(log, bounded=True)
    assert bounded["verified_from"] > 0, bounded
    assert bounded["notes"], "a bounded verify said nothing about its range"
    assert any("checkpoint" in n and "checks all" in n for n in bounded["notes"]), (
        bounded["notes"])

    full = AL.verify(log)
    assert not full["ok"], (
        "the full verify did not find a record edited before the checkpoint")
    assert any(p["kind"] in ("mac", "chain", "link", "unkeyed")
               for p in full["problems"]), full["problems"]


def test_a_truncated_tail_is_found_by_both_verifies(tmp_path):
    """A cut tail is the fault the head/anchor pair exists for."""
    log = _big_log(tmp_path, size=STRUCTURE)
    lines = _bytes(log)
    kept = lines[:-3]
    log.write_bytes(b"\n".join(kept) + b"\n")   # the head file is left behind

    for bounded in (True, False):
        report = AL.verify(log, bounded=bounded)
        assert not report["ok"], f"a cut tail passed (bounded={bounded})"
        kinds = {p["kind"] for p in report["problems"]}
        assert kinds & {"head", "anchor", "checkpoint"}, (
            f"bounded={bounded}: {report['problems']}")


# ---------------------------------------------------------------------------
# Fail closed
# ---------------------------------------------------------------------------

def test_a_log_that_ends_exactly_on_its_checkpoint_is_still_verified(
        tmp_path):
    """The boundary the threshold creates, stated rather than hidden.

    The writer checkpoints when the log has grown ``CHECKPOINT_BYTES``, so a
    log that was appended to and stopped CAN end exactly on a checkpoint.
    Nothing then follows it, and the only bytes a bounded read can vouch for
    are the checkpoint's own line -- which it does verify: that line is
    hashed and compared against the store's signed record before the verdict
    is given, and ``bytes_checked`` must count it.

    The failing inputs, both of which this found:
    * a bounded verify that reported ``bytes_checked == 0`` for such a log --
      the count excluded the one line that WAS checked;
    * a bounded verify that returned ok without hashing anything at all. The
      line is hashed, so the second record added below is the control: an
      in-place edit of it makes the same call fail.
    """
    log = tmp_path / "state" / "audit.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    i = 0
    while True:
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo r{i} ",
                                 extra={"output": "y" * 20_000}),
                  log_path=log)
        i += 1
        record, _why = AL._read_checkpoint(log)
        if record and int(record["size"]) == log.stat().st_size:
            break                       # ended exactly on a checkpoint
        # FAIL, do not spin. A mutant that stops the writer from recording a
        # checkpoint leaves this loop true forever, and a run the harness has
        # to kill reports NO verdict -- which is how one hang hid all 25
        # mutants (2026-12-09). The bound is generous against the healthy
        # count (a checkpoint every ~4 MB, ~200 records at 20 kB each) and
        # turns the mutant into a fast, reported failure. The filler goes in
        # ``extra`` for the reason ``_big_log`` states: ``command`` is capped
        # at 500 chars, ``extra`` is not.
        assert i <= 400, (
            f"no checkpoint after {i} appends ({log.stat().st_size} bytes): "
            "the writer stopped recording one, or one is not readable")

    on_boundary = AL.verify(log, bounded=True)
    assert on_boundary["ok"], on_boundary["problems"]
    assert on_boundary["bytes_checked"] > 0, (
        "a bounded verify of a log ending on its checkpoint checked no bytes: "
        "the checkpoint's own line was not counted (or not hashed)")
    assert on_boundary["verified_from"] > 0, on_boundary
    # ... and it really did hash that line: edit it in place, keeping every
    # length, and the same call must now fail.
    data = log.read_bytes()
    lines = data.split(b"\n")
    at = lines[-2].find(b"echo r")
    assert at > 0
    lines[-2] = (lines[-2][:at] + b"ECHO r" + lines[-2][at + len(b"echo r"):])
    log.write_bytes(b"\n".join(lines))
    edited = AL.verify(log, bounded=True)
    assert not edited["ok"], "the checkpoint's own line was never hashed"
    assert any(p["kind"] == "checkpoint" for p in edited["problems"])


def test_a_missing_checkpoint_is_unverified_never_ok(tmp_path):
    """No checkpoint on a big log is "could not verify cheaply", not "fine".

    The failing input: a reader that falls back to "ok" (or to nothing) when
    it finds no checkpoint reads a 40 MB log as intact without reading it.
    """
    log = _big_log(tmp_path, size=STRUCTURE)
    name = AL._checkpoint_name(log)
    path = name and (tmp_path / "trust_store" / name)
    assert path.exists(), f"the writer recorded no checkpoint at {path}"
    path.unlink()

    report = AL.verify(log, bounded=True)
    assert not report["ok"], "a missing checkpoint reported the chain intact"
    assert any(p["kind"] == "checkpoint" for p in report["problems"])


def test_a_checkpoint_whose_signature_does_not_match_is_unverified(tmp_path):
    """The store's own record is signed; a forgeable one verifies nothing."""
    from delfin.agent import trust_store

    log = _big_log(tmp_path, size=STRUCTURE)
    name = AL._checkpoint_name(log)
    record, why = AL._read_checkpoint(log)
    assert why == "" and record is not None
    record = dict(record)
    record["mac"] = "0" * 64            # the shape of a signature, not one
    assert trust_store.write_record(name, record)

    report = AL.verify(log, bounded=True)
    assert not report["ok"], "a checkpoint with a forged signature verified"
    assert any(p["kind"] == "checkpoint" for p in report["problems"])


def test_a_checkpoint_that_a_process_without_the_key_cannot_write(tmp_path,
                                                                 monkeypatch):
    """No key, no checkpoint -- and then no bounded verify either.

    The writer does not record an unsigned checkpoint (an attacker could
    then write one), and the reader refuses rather than trusting it. Both
    halves fail closed, and this test is what keeps them from being
    "simplified" into a fallback that says ok.
    """
    from delfin.agent import trust_store
    log = _big_log(tmp_path, size=STRUCTURE)
    name = AL._checkpoint_name(log)
    assert (tmp_path / "trust_store" / name).exists()
    (tmp_path / "trust_store" / name).unlink()

    monkeypatch.setattr(trust_store, "derived_key", lambda purpose, create=True: None)
    monkeypatch.setattr(trust_store, "mac", lambda *a, **k: "")
    trust_store.forget_cached_keys()

    assert AL._write_checkpoint(log, "0" * 64, 123) is False, (
        "an unsigned checkpoint was recorded")
    report = AL.verify(log, bounded=True)
    assert not report["ok"], "a checkpoint nobody could sign verified the chain"


# ---------------------------------------------------------------------------
# Review findings: the success path stays bounded, line numbers are the log's,
# and a rotation does not leave the new log behind a stale checkpoint
# ---------------------------------------------------------------------------

def test_a_clean_bounded_verify_never_reads_the_prefix(tmp_path, monkeypatch):
    """The prefix line count is for describing a fault, not for every line.

    The failing input: the loop added the prefix's line count to every line
    number up front, so a clean bounded verify still read every byte before
    the checkpoint (to count its newlines) -- O(the log), not O(the tail).
    """
    log = _big_log(tmp_path, size=STRUCTURE)
    calls = []
    monkeypatch.setattr(AL, "_lines_before",
                        lambda path, offset: calls.append(offset) or 0)
    report = AL.verify(log, bounded=True)
    assert report["ok"], report["problems"]
    assert report["verified_from"] > 0, report
    assert calls == [], f"a clean bounded verify counted the prefix: {calls}"


def test_a_bounded_problem_names_the_logs_own_line_numbers(tmp_path):
    """A cut tail and an edited record are reported at the log's line, not at
    a byte offset or a position in the tail that was read."""
    log = _big_log(tmp_path, size=STRUCTURE)
    lines = _bytes(log)
    _tamper(log, len(lines) - 1)
    edited = AL.verify(log, bounded=True)
    full = AL.verify(log)
    assert {(p["line"], p["kind"]) for p in edited["problems"]} == {
        (p["line"], p["kind"]) for p in full["problems"]}, (
        edited["problems"], full["problems"])

    kept = _bytes(log)[:-2]
    log.write_bytes(b"\n".join(kept) + b"\n")
    cut = AL.verify(log, bounded=True)
    ends = {p["line"] for p in cut["problems"] if p["kind"] in ("head", "anchor")}
    assert ends == {len(kept)}, (len(kept), cut["problems"])


def test_a_rotated_log_is_not_judged_by_the_previous_logs_checkpoint(tmp_path):
    """After a weekly rotation the active path starts again from zero bytes,
    while the trust store still holds the old log's checkpoint under the same
    name. The writer must start a fresh one, or the new log is UNVERIFIED in
    bounded time until it outgrows the old one -- and reported as "cut off".
    """
    log = _big_log(tmp_path, size=2 * AL.CHECKPOINT_BYTES + 500_000)
    old, _why = AL._read_checkpoint(log)
    assert old is not None and int(old["size"]) > AL.CHECKPOINT_BYTES + 100_000
    # What ``_rotate_if_needed`` does: the log and its head file move aside.
    log.rename(log.with_name("audit-2000-W01.log"))
    AL.head_path(log).rename(AL.head_path(log.with_name("audit-2000-W01.log")))
    filler = "z" * 20_000
    n = 0
    while not log.exists() or log.stat().st_size <= AL.CHECKPOINT_BYTES + 100_000:
        n += 1
        assert n <= 1_000, "the new log stopped growing"
        AL.append(AL.make_record(tool="bash", decision="auto",
                                 command=f"echo new {n}",
                                 extra={"output": filler}), log_path=log)
    assert log.stat().st_size < int(old["size"]), "the new log outgrew the old"
    report = AL.verify(log, bounded=True)
    assert report["ok"], report["problems"]
    assert report["verified_from"] > 0, report
