"""An invalid byte in the audit log does not move a follower's offset.

``audit_steps.steps_since`` returns a byte offset for the next read. With a
line still being written at the end, it counted the kept part by re-encoding
the DECODED text, in which one invalid byte had become U+FFFD (three bytes in
UTF-8). The offset overshot by two bytes per invalid byte, the next read began
inside the unfinished line, and the record completing across the two reads
was parsed from neither (measured on origin/main 892d55cc1: offset 15 for a
13-byte first line; the denied record never reached the stream).
"""
from __future__ import annotations

from delfin.agent import audit_log as AL

FIRST = b'{"cmd": "\xff", "decision": "ok"}\n'


def test_the_offset_is_the_file_byte_position(tmp_path):
    log = tmp_path / "audit.log"
    log.write_bytes(FIRST + b'{"tool": "bash", "decision": "den')
    rows, offset = AL.steps_since(0, log_path=log)
    assert len(rows) == 1
    assert offset == len(FIRST)


def test_a_record_completed_across_two_reads_arrives(tmp_path):
    log = tmp_path / "audit.log"
    log.write_bytes(FIRST + b'{"tool": "bash", "decision": "den')
    _rows, offset = AL.steps_since(0, log_path=log)
    with log.open("ab") as fh:
        fh.write(b'ied", "reason": "deny list"}\n')
    rows, end = AL.steps_since(offset, log_path=log, denied_only=True)
    assert [r.get("reason") for r in rows] == ["deny list"]
    assert end == log.stat().st_size


def test_valid_utf8_follows_as_before(tmp_path):
    """Control: multi-byte UTF-8 (no invalid byte) gave the right offset
    before and after."""
    log = tmp_path / "audit.log"
    first = '{"cmd": "ls \u00e4\u00f6\u00fc", "decision": "ok"}\n'.encode()
    log.write_bytes(first + b'{"tool": "bash", "decision": "den')
    _rows, offset = AL.steps_since(0, log_path=log)
    assert offset == len(first)
    with log.open("ab") as fh:
        fh.write(b'ied"}\n')
    rows, _ = AL.steps_since(offset, log_path=log, denied_only=True)
    assert [r["tool"] for r in rows] == ["bash"]
