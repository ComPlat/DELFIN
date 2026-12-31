"""Control characters never survive a redaction into terminal-facing text.

RED on the base for the reason it names: ``delfin.agent.debrief`` does not
exist there, so each test's import fails -- the import is inside each test,
so the file still COLLECTS on the base and every test fails for its own
reason. On HEAD these tests were RED first (ESC survived ``redact_evidence``
and the ``_evidence`` excerpt verbatim) and turned GREEN by the C0-strip in
``redact_evidence`` and ``redacted``.

Why: ``render()`` prints ``evidence`` raw (cli_debrief.py's default path) and
``_evidence()`` renders excerpts into a wave package body; ``json.dumps``
escapes only the ``--json`` branch, so a terminal escape (ESC, BEL, OSC-52
clipboard theft, CSI) planted by tool output travels through a debrief or a
package brief to a person's terminal unless the REDACTION itself strips it.
"""

from __future__ import annotations

import pytest


def test_redact_evidence_strips_escape_bytes():
    """ESC, BEL and an OSC-52 opener do not survive redact_evidence."""
    from delfin.agent.debrief import redact_evidence

    out = redact_evidence("tool result ok \x1b]52;0;secret-here\x07 next line")
    assert "\x1b" not in out, repr(out)
    assert "\x07" not in out, repr(out)
    assert "52;c" not in out, repr(out)


def test_redact_evidence_strips_csi_and_colour():
    """A CSI colour sequence (the shape a hostile tool prints) is gone."""
    from delfin.agent.debrief import redact_evidence

    out = redact_evidence("pre \x1b[3;J~CLM \x1b[92mGREEN\x1b[0m post")
    assert "\x1b" not in out, repr(out)
    # payload text after the ESC is inert; readable words survive
    assert "pre" in out and "GREEN" in out and "post" in out


def test_redact_evidence_strips_other_c0():
    """CR/LF and other C0 control bytes become a space, so the words a
    CR/LF separated stay separated."""
    from delfin.agent.debrief import redact_evidence

    out = redact_evidence("line one\r\nline two\x0bline three\ttab")
    assert "\r" not in out, repr(out)
    assert "\n" not in out, repr(out)
    assert "\x0b" not in out, repr(out)
    assert "line one line two line three tab" == out


def test_redact_evidence_still_readable_and_bounded():
    """The strip does not eat the readable text or the length bound."""
    from delfin.agent.debrief import redact_evidence, EVIDENCE_MAX

    out = redact_evidence("plain words only \x1b[31m with a hidden ESC")
    assert "plain words only" in out
    assert "with a hidden ESC" in out
    assert len(out) <= EVIDENCE_MAX


def test_redacted_strips_escape_bytes():
    """The swarm redaction (findings.py) strips ESC too, so a future
    caller that prints raw cannot regress the queue path."""
    from delfin.agent.swarm.findings import redacted

    out = redacted("pre \x1b[3;J~CLM \x1b]52;c;file:///tmp/x post \x1b[92mGREEN\x1b[0m")
    assert "\x1b" not in out, repr(out)
    # payload text after the ESC is inert without the byte; readable words survive
    assert "pre" in out and "post" in out


def test_evidence_package_body_has_no_escape_byte():
    """_evidence renders the excerpt through redacted(), so the package
    body a member reads carries no ESC byte."""
    from delfin.agent.swarm.findings import _evidence

    g = {
        "sightings": 1,
        "count": 1,
        "tool": "bash",
        "codes": [],
        "gates": [],
        "files": [],
        "excerpts": ["pre \x1b[3;J~CLM \x1b]52;c;file:///tmp/x post \x1b[92mGREEN\x1b[0m"],
    }
    body = _evidence(g)
    assert "\x1b" not in body, repr(body)
    # payload text after the ESC is inert without the byte (the adversary
    # reviewer's own measured fix keeps it readable); excerpt still there.
    assert "pre" in body


def test_render_output_has_no_escape_byte():
    """render() prints evidence raw (cli_debrief's default path): the
    product's layering redacts at sighting creation -- check_repeat_approval
    runs redact_evidence over the evidence string -- so render's output
    carries no ESC when fed what the product actually builds."""
    from delfin.agent import debrief as _deb

    marks = _deb.SessionMarks(events=[
        {"type": "permission.asked", "tool": "bash",
         "command": "printf \"\\x1b]52;c;URL\"", "line": 1},
        {"type": "permission.asked", "tool": "bash",
         "command": "printf \"\\x1b]52;c;URL\"", "line": 2},
    ])
    sightings = _deb.check_repeat_approval(marks)
    data = {
        "session_id": "s1",
        "title": "t",
        "ok": True,
        "findings": [
            {"kind": s.kind, "gate": s.gate, "count": s.line,
             "tools": [s.tool], "evidence": s.evidence, "suggestion": ""}
            for s in sightings
        ],
        "notes": [],
        "written": "",
    }
    assert sightings, "the hostile command must produce a sighting"
    text = _deb.render(data)
    assert "\x1b" not in text, repr(text)


def test_redact_evidence_fail_closed_when_input_mangled():
    """The fail-closed contract holds with the strip in: an object whose
    str() raises yields \"\", never raw text."""
    from delfin.agent.debrief import redact_evidence

    class Boom:
        def __str__(self):
            raise RuntimeError("no")

    assert redact_evidence(Boom()) == ""


def test_read_events_refuses_a_log_over_the_size_cap(tmp_path, monkeypatch):
    """_read_events bounds its parser: a log over MAX_LOG_BYTES is refused
    (ok=False, the path read_session turns into marks.unreadable), never
    read whole -- a runaway log answers "unreadable" instead of an
    unbounded parse. The cap is shrunk through the module for the test, so
    the trigger is the real refusal path without a 100 MB file."""
    import json as _json

    from delfin.agent import debrief as _deb

    lines = [{"type": "permission.asked", "tool": "bash", "line": i}
             for i in range(10)]
    body = "".join(_json.dumps(l) + "\n" for l in lines)

    real = tmp_path / "real.jsonl"
    real.write_text(body)
    events, ok = _deb._read_events(real)
    assert ok is True and len(events) == 10

    monkeypatch.setattr(_deb, "MAX_LOG_BYTES", 1 << 20)  # 1 MB bound
    huge = tmp_path / "huge.jsonl"
    huge.write_bytes(body.encode() + b"0" * (1 << 20))
    events, ok = _deb._read_events(huge)
    assert ok is False, "over the cap the debrief must refuse, not read"
    assert events == []
