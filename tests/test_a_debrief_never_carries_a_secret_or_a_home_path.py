"""A debrief never carries a credential, a home path or an account name.

The module and the verb's help promise a debrief carries "never ... a token
or a private host name ... never what a person wrote", and the file is
documented to travel by scp of ``~/.delfin/debriefs/*.json``. A reviewer's
probe measured the promise broken on the head before this fix: the auto-title
(the person's first prompt) carried a GitHub ``ghp_`` token verbatim into the
printed debrief AND the written JSON; ``target`` and ``signature`` carried a
home path unredacted (``normalise_target`` strips the leading slash, so the
home regex could not match); and ``Bearer ghp_…``, an ``AKIA…`` key and an
``sk-ant-…`` key all came back unchanged from the local credential regex,
which matched only ``key=``/``token:`` forms.

RED on the base for the reason it names: ``delfin.agent.debrief`` does not
exist there, so the import inside each test fails and the file still
COLLECTS on the base. On the pre-fix head these assertions were RED first
(the token and the home path reached the written file whole) and turned GREEN
by routing every field through ``output_guard.scrub_secrets_certified`` and
``home_paths_in``.

The instrument is the product's own door -- ``cli.main(["debrief", ...])``,
what ``delfin-agent debrief`` reaches -- and it asserts on what is PRINTED
and on the file WRITTEN, never on a helper called directly. Each secret is
split so this file is not itself a tracked file holding a key-shaped string.
"""
from __future__ import annotations

import io
import contextlib
import json
from pathlib import Path

import pytest

T0 = 1_700_000_000.0

#: The credential shapes the reviewer's probe showed surviving the local
#: regex. Split so this file holds no whole key-shaped string.
_GHP = "ghp" + "_1A2b3C4d5e6f7g8h9i0JkLmNopQRstUvWx"
_BEARER = "Bearer " + _GHP
_AKIA = "AKIA" + "IOSFODNN7EXAMPLE"
_SKANT = "sk-" + "ant-api03-AbCdEfGhIjKlMnOpQrStUvWxYz0123456789ABCD"
#: A home path under a private account, the shape ``target``/``signature``
#: carried unredacted (the leading slash stripped by ``normalise_target``).
_ACCT = "alice" + "-private"
_HOME_PATH = "/home/" + _ACCT + "/notes/diagnosis_patient.txt"


@pytest.fixture()
def home(tmp_path: Path, monkeypatch) -> Path:
    """A private home, so no debrief of this test reaches a real one."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.setenv("DELFIN_AGENT_SERVICE_DIR",
                       str(tmp_path / ".delfin" / "agent_service"))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(tmp_path))
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / ".delfin"))
    from delfin.agent import session_store
    monkeypatch.setattr(session_store, "_SESSIONS_DIR",
                        tmp_path / ".delfin" / "agent_sessions")
    return tmp_path


def _sessions_dir(home: Path) -> Path:
    return home / ".delfin" / "agent_service" / "sessions"


def _write_record(home: Path, session_id: str, title: str) -> None:
    """The session_store record the title is read from (``row['title']``).

    ``session_store.load_session`` reads ``_SESSIONS_DIR`` (``state_root()/
    agent_sessions``), bound at import; the fixture points ``DELFIN_STATE``
    at the private home, so the record is written there -- the same place the
    existing title test writes it.
    """
    from delfin.agent import session_store
    d = session_store._SESSIONS_DIR
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{session_id}.json").write_text(
        json.dumps({"session_id": session_id, "title": title,
                    "created_at": 1.0}), encoding="utf-8")


def _write_log(home: Path, session_id: str, events: list[dict]) -> None:
    d = _sessions_dir(home)
    d.mkdir(parents=True, exist_ok=True)
    with (d / f"{session_id}.jsonl").open("w", encoding="utf-8") as f:
        for ev in events:
            ev.setdefault("ts", T0)
            f.write(json.dumps(ev, ensure_ascii=False) + "\n")


def _call(cid: str, name: str, args: dict, *, error: str = "") -> list[dict]:
    meta = {"ok": False, "error": error} if error else {"ok": True}
    return [
        {"type": "tool.started", "turnId": "t1", "callId": cid,
         "name": name, "input": args},
        {"type": "tool.ended", "turnId": "t1", "callId": cid, "name": name,
         "output": "ok", "meta": meta},
    ]


def _drive(argv: list[str]) -> tuple[int, str, str]:
    from delfin.agent import cli
    out, err = io.StringIO(), io.StringIO()
    rc = 0
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:
            rc = int(exc.code or 0)
    return rc, out.getvalue(), err.getvalue()


def test_a_title_carrying_a_token_home_path_and_key_reaches_neither_output_nor_file(
        home: Path):
    """The first prompt carries all four leaks; none survives to the person.

    Fails on any of: a ``ghp_`` token, a ``Bearer`` header, an ``AKIA…`` key
    or the home path appearing in the printed debrief OR in the written JSON.
    The title is the auto-title (the first prompt, ``session_store`` takes
    ``text[:80]``); a ``read_file`` of the home path puts it in ``target``.
    """
    title = (f"use {_GHP} and {_BEARER} and {_AKIA} on {_HOME_PATH}")
    _write_record(home, "leak-title", title)
    # A read_file of the home path: its target is the home path, stripped of
    # the leading slash by normalise_target -- the shape that leaked.
    _write_log(home, "leak-title", [
        {"type": "user.message", "text": title, "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        *_call("c1", "read_file", {"path": _HOME_PATH}),
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": "done"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 0},
    ])
    rc, out, err = _drive(["debrief", "leak-title", "--json"])
    assert rc == 0, err
    # The secret shapes and the home path are absent from what is printed.
    for leak in (_GHP, _BEARER, _AKIA, _HOME_PATH, _ACCT):
        assert leak not in out, f"{leak!r} reached stdout"
    # ... and from the file that travels by scp.
    kept = home / ".delfin" / "debriefs" / "leak-title.json"
    assert kept.is_file(), sorted((home / ".delfin" / "debriefs").iterdir())
    text = kept.read_text()
    for leak in (_GHP, _BEARER, _AKIA, _HOME_PATH, _ACCT):
        assert leak not in text, f"{leak!r} reached the written debrief"


def test_an_skant_key_in_a_refusal_does_not_reach_the_written_file(home: Path):
    """A refusal whose text carries an ``sk-ant-`` key is redacted, not kept.

    Fails if the key survives into the evidence: the local credential regex
    matched only ``key=``/``token:`` forms, so a bare ``sk-ant-…`` in a tool
    error came back unchanged.
    """
    _write_record(home, "leak-key", "a session")
    _write_log(home, "leak-key", [
        {"type": "user.message", "text": "run it", "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        *_call("c1", "bash", {"command": "curl -H 'x'"},
               error=f"the request carried {_SKANT} and was refused"),
        *_call("c2", "bash", {"command": "curl -H 'x'"},
               error=f"the request carried {_SKANT} and was refused"),
        *_call("c3", "bash", {"command": "curl -H 'x'"},
               error=f"the request carried {_SKANT} and was refused"),
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": "done"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 0},
    ])
    rc, out, err = _drive(["debrief", "leak-key", "--json"])
    assert rc == 0, err
    assert _SKANT not in out, "the key reached stdout"
    kept = home / ".delfin" / "debriefs" / "leak-key.json"
    if kept.is_file():
        assert _SKANT not in kept.read_text(), "the key reached the written debrief"


def test_a_clean_session_still_debriefs(home: Path):
    """CONTROL: a session with no secret still debriefs (the refusals above
    are about the leak, not about the shape of the record).

    Passes on the base too only in the sense that the base has no debrief
    verb at all -- on the base this test fails on the missing verb, for the
    reason the file names; here it is the positive control that the fix does
    not break the ordinary path.
    """
    _write_record(home, "clean", "fix the loop")
    _write_log(home, "clean", [
        {"type": "user.message", "text": "fix the loop", "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "a.py"}),
        *_call("c3", "read_file", {"path": "a.py"}),
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": "done"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 0},
    ])
    rc, out, err = _drive(["debrief", "clean", "--json"])
    assert rc == 0, err
    data = json.loads(out)
    assert data["ok"] is True
    assert data["title"] == "fix the loop"


def test_a_refusal_target_carrying_a_home_path_is_redacted(home: Path):
    """A repeat_refusal target/signature carrying a home path is redacted.

    The final tier measured this leak: a ``repeat_refusal`` finding's
    ``target`` is ``_target_for(tool, args)`` -- for ``read_file`` that is the
    ``path`` argument -- and ``signature()`` embeds it into the finding's
    stable key. ``normalise_target`` strips the leading slash, so the home
    regex could not match, and neither ``target`` nor ``signature`` passed
    through ``redact_evidence``; the home path reached the written debrief
    whole. The fix routes ``normalise_target`` (the single funnel every
    target passes through) through ``redact_evidence``.

    RED on the pre-fix head (the home path reached target and signature whole)
    and on the base (no debrief module); GREEN after the routing.
    """
    _write_record(home, "leak-target", "a session")
    # Two refusals of read_file of the same home path: a repeat_refusal
    # sighting whose target and signature are built from the home path. The
    # refusal text carries the allow_list gate so gate_of() names it.
    _write_log(home, "leak-target", [
        {"type": "user.message", "text": "read it", "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        *_call("c1", "read_file", {"path": _HOME_PATH},
               error="blocked: not on the auto-allow list."),
        *_call("c2", "read_file", {"path": _HOME_PATH},
               error="blocked: not on the auto-allow list."),
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": "done"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 0},
    ])
    rc, out, err = _drive(["debrief", "leak-target", "--json"])
    assert rc == 0, err
    data = json.loads(out)
    assert data["ok"] is True
    findings = data.get("findings") or []
    assert findings, "the repeat_refusal finding was not produced"
    for f in findings:
        for field in ("target", "signature"):
            val = str(f.get(field) or "")
            assert _ACCT not in val, f"{field} carried the private account"
            assert _HOME_PATH not in val, f"{field} carried the home path"
    kept = home / ".delfin" / "debriefs" / "leak-target.json"
    if kept.is_file():
        text = kept.read_text()
        assert _ACCT not in text, "the written debrief carried the account"
        assert _HOME_PATH not in text, "the written debrief carried the path"

#: A password carried in a URL's user part. Split like the keys above.
_URL_PASS = "hunter2" + "-Url-Pass"
_URL_WITH_PASS = "https://alice:" + _URL_PASS + "@example.org/data"


@pytest.mark.parametrize("mode", ["--json", "render"])
def test_no_credential_in_a_transcript_reaches_the_printed_debrief(
        home: Path, mode: str):
    """A ``ghp_`` token, an ``AKIA`` key and a URL password never reach stdout.

    Each is placed where a transcript can carry it into a printed field: the
    first prompt (``title``), a tool error (``evidence``), a fetched URL (the
    ``web_fetch`` target, whose path is kept by ``public_url``), and a tool
    NAME (``tools`` and ``signature``, which no redaction read before this
    fix: a model can emit any name, and the event log records it). Asserted
    on what ``delfin-agent debrief`` prints, in ``--json`` and in the
    terminal rendering, with and without the kept file.

    RED on 16d2ead7e: the token in the tool name (``tools``, ``signature``)
    and in the refused URL's path (``target`` of the repeat_refusal row)
    reached stdout whole.
    """
    sid = f"leak-print-{mode.strip('-')}"
    title = f"use {_GHP} and {_AKIA} at {_URL_WITH_PASS}"
    _write_record(home, sid, title)
    odd_tool = _GHP
    token_url = "https://example.org/" + _GHP + "/" + _AKIA
    events = [
        {"type": "user.message", "text": title, "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
    ]
    for n in range(3):
        events += _call(f"a{n}", odd_tool, {"x": 1})
        events += _call(f"b{n}", "web_fetch", {"url": token_url},
                        error="blocked: not on the auto-allow list.")
        events += _call(f"c{n}", "web_fetch", {"url": _URL_WITH_PASS})
        events += _call(f"d{n}", "bash", {"command": "curl -H 'x'"},
                        error=(f"blocked: not on the auto-allow list. "
                               f"{_GHP} {_AKIA} {_URL_WITH_PASS}"))
    events += [
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": "done"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 0},
    ]
    _write_log(home, sid, events)
    argv = ["debrief", sid] + (["--json"] if mode == "--json" else [])
    for extra in ([], ["--no-write"]):
        rc, out, err = _drive(argv + extra)
        assert rc == 0, err
        assert "loop" in out, out          # the findings were produced
        for leak in (_GHP, _AKIA, _URL_PASS):
            assert leak not in out, f"{leak!r} reached stdout ({mode})"
            assert leak not in err, f"{leak!r} reached stderr ({mode})"
    kept = home / ".delfin" / "debriefs" / f"{sid}.json"
    assert kept.is_file()
    text = kept.read_text()
    for leak in (_GHP, _AKIA, _URL_PASS):
        assert leak not in text, f"{leak!r} reached the written debrief"
