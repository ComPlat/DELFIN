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
    offset is the first byte after the final newline, and the digest is
    SHA-256 of exactly those bytes -- the values the signed seal record
    carries."""
    _require_bundle()
    log = _make_log(tmp_path / "log", lines=4)
    data = log.read_bytes()
    offset, digest = audit_cmd.seal_cover(log)
    # the last record line starts right after the last newline
    assert data[offset - 1:offset] == b"\n"
    assert digest == hashlib.sha256(data[:offset]).hexdigest()
    # a one-byte edit INSIDE the covered span changes the digest the seal
    # records: acceptance lapses (the polarity the seal keeps). The edit
    # lands in the first record's bytes -- the cover ends before the last
    # line, so a trailing-newline-only edit is not vouched for.
    forged = tmp_path / "forged.log"
    forged.write_bytes(data.replace(b"10:00", b"10:09", 1))
    _, digest_forged = audit_cmd.seal_cover(forged)
    assert digest_forged != digest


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
