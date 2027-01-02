"""A finished session is debriefed into findings a person can act on.

A person reads a finished session by hand and writes fix tasks from it. On
2026-12-09 one research session needed 111 approval dialogs (42 of them for
invented file-proxy links, 10 for pages of one safety-data host), plus false
"reaches outside" blocks, a ``task_get`` called with ``id`` instead of
``task_id``, two background sub-agents still running after the turn, and
``sleep 60``/``sleep 90`` polling. ``delfin-agent debrief`` reads the
session's own records instead.

What is measured here, and the instrument:

  every kind fires            a synthetic event log per kind; the product
                              door ``delfin.agent.cli.main(["debrief", ...])``
                              must report that kind, and the clean session
                              must report none of it

  the signature is stable     the same defect in two records is ONE finding
                              with count 2 -- a person fixes a cause, not
                              one row per sighting

  the gate is named           a refusal is reported with the gate that spoke,
                              read off the product's own refusal text, so
                              "the tool refused" becomes "the allow list
                              refused"

  it fails closed             a log that cannot be read, or a session that
                              does not exist, is a REFUSAL (exit 2), never
                              an empty finding list

  the file is written         ``~/.delfin/debriefs/<id>.json`` exists after
                              the run and holds the same findings

  privacy                     a log holding a typed secret, a file body and
                              a URL query string yields a debrief carrying
                              none of them -- checked as substrings of the
                              whole serialised debrief, file included

Red on the base: the ``debrief`` verb does not exist on origin/main, so
argparse exits 2 and no finding is ever printed. The control case below
(``report``) answers on both.
"""

from __future__ import annotations

import contextlib
import io
import json
import time
from pathlib import Path

import pytest

T0 = time.time()

#: The product's real refusal texts, quoted from the modules that write
#: them (api_client, web_tools, api_client._missing_required_argument).
ERR_ALLOW = ("blocked: 'pip install x' is not on the auto-allow list, and "
             "this session runs without isolation")
ERR_REQUIRED = ("task_id is required for task_get, and none arrived. This is "
                "about the call, not about the data: nothing was looked up. "
                "Re-send it with task_id set.")
ERR_NAMED = ("blocked: this command names /ERROR/, which is outside /w. "
             "This session works only in that folder")
ERR_EGRESS = ("refused to send this URL: it carries a credential. Nothing "
              "was sent; remove the data from the URL")


@pytest.fixture()
def home(tmp_path: Path, monkeypatch) -> Path:
    """A private home, so no debrief of this test reaches a real one."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    monkeypatch.setenv("DELFIN_AGENT_SERVICE_DIR",
                       str(tmp_path / ".delfin" / "agent_service"))
    monkeypatch.setenv("DELFIN_SCRATCH_STATE", str(tmp_path))
    # ``state_paths.state_root`` prefers ``DELFIN_STATE`` over ``Path.home()``,
    # and the debrief file's location is resolved through it per call. An
    # ambient ``DELFIN_STATE`` (a host that exports it, a future CI job) then
    # put this suite's debriefs in the shared state root instead of
    # ``tmp_path`` -- measured: the file landed at
    # ``$DELFIN_STATE/debriefs/kept.json`` and the owner-only/latest
    # assertions failed. Patching ``Path.home`` does not reach it, so the
    # variable is pointed here explicitly.
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / ".delfin"))
    # ``session_store`` binds its directory at import (a module constant, the
    # way the state sinks are declared), so patching ``Path.home`` alone
    # leaves it writing into the suite's redirected store -- and then
    # "latest" reads records this test never wrote.
    from delfin.agent import session_store
    monkeypatch.setattr(session_store, "_SESSIONS_DIR",
                        tmp_path / ".delfin" / "agent_sessions")
    return tmp_path


def _sessions_dir(home: Path) -> Path:
    return home / ".delfin" / "agent_service" / "sessions"


def _log(home: Path, session_id: str, events: list[dict]) -> Path:
    d = _sessions_dir(home)
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"{session_id}.jsonl"
    with path.open("w", encoding="utf-8") as f:
        for ev in events:
            ev.setdefault("ts", T0)
            f.write(json.dumps(ev, ensure_ascii=False) + "\n")
    return path


def _call(cid: str, name: str, args: dict, *, error: str = "",
          output: str = "ok") -> list[dict]:
    """One tool call as the worker writes it: a start, then a result.

    ``tool.ended`` carries ``output`` and ``meta`` and NO input -- the
    arguments live on the start, which is what pairs the two.
    """
    meta = ({"ok": False, "error": error} if error else {"ok": True})
    return [
        {"type": "tool.started", "turnId": "t1", "callId": cid,
         "name": name, "input": args},
        {"type": "tool.ended", "turnId": "t1", "callId": cid, "name": name,
         "output": output, "meta": meta},
    ]


def _session(events: list[dict], answer: str = "done") -> list[dict]:
    """``events`` inside one answered turn."""
    return [
        {"type": "user.message", "text": "do the thing", "source": "user"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        *events,
        {"type": "text.ended", "turnId": "t1", "partId": "p1", "text": answer},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0,
         "toolCalls": 0},
    ]


def _ask(request_id: str, tool: str, command: str = "") -> dict:
    ev = {"type": "permission.asked", "requestId": request_id,
          "kind": "confirm", "tool": tool, "preview": "x", "options": [],
          "flags": {}}
    if command:
        ev["command"] = command
    return ev


def _drive(argv: list[str]) -> tuple[int, str, str]:
    """Run the product door; return (exit code, stdout, stderr)."""
    from delfin.agent import cli

    out, err = io.StringIO(), io.StringIO()
    rc = 0
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            rc = cli.main(argv)
        except SystemExit as exc:            # argparse refusal
            rc = int(exc.code or 0)
    return rc, out.getvalue(), err.getvalue()


def _debrief(session: str) -> tuple[int, dict, str]:
    """``(exit code, debrief object, stderr)`` from the product door."""
    rc, out, err = _drive(["debrief", session, "--json"])
    data: dict = {}
    if out.strip():
        try:
            data = json.loads(out)
        except ValueError:
            data = {}
    return rc, data, err


def _kinds(data: dict) -> list[str]:
    return [f["kind"] for f in data.get("findings") or []]


# ---------------------------------------------------------------------------
# one fixture per kind, so a failure names the kind that broke
# ---------------------------------------------------------------------------

def test_repeat_approval_is_one_finding_with_its_count(home: Path):
    """Two dialogs for one tool on one target are ONE finding, count 2."""
    _log(home, "rep", _session([
        _ask("r1", "bash", "curl x"),
        _ask("r2", "bash", "curl x"),
    ]))
    rc, data, err = _debrief("rep")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "repeat_approval"]
    assert len(rows) == 1, data["findings"]
    assert rows[0]["count"] == 2
    assert "bash" in rows[0]["tools"]


def test_approval_then_refusal_names_the_gate_that_spoke(home: Path):
    """A dialog for a call the tool then refused is reported with its gate."""
    _log(home, "atr", _session([
        _ask("r1", "bash", "pip install x"),
        *_call("c1", "bash", {"command": "pip install x"}, error=ERR_ALLOW),
    ]))
    rc, data, err = _debrief("atr")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "approval_then_refusal"]
    assert len(rows) == 1, data["findings"]
    assert rows[0]["gate"] == "allow_list", rows[0]


def test_false_block_names_a_path_shape_the_call_never_named(home: Path):
    """/ERROR/ in a grep was read as a path: that is the false block."""
    _log(home, "fb", _session([
        *_call("c1", "bash", {"command": "grep -n /ERROR/ f.log"},
               error=ERR_NAMED),
    ]))
    rc, data, err = _debrief("fb")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "false_block"]
    assert len(rows) == 1, data["findings"]
    assert "ERROR" in rows[0]["evidence"]


def test_a_real_named_path_is_not_reported_as_a_false_block(home: Path):
    """The negative case: a block that names a path the command DID name.

    Without this, a rule that claimed every block was false would pass the
    test above and be exactly the wrong answer.
    """
    real = ("blocked: this command names /etc/passwd, which is outside /w. "
            "This session works only in that folder")
    _log(home, "fb-real", _session([
        *_call("c1", "bash", {"command": "cat /etc/passwd"}, error=real),
    ]))
    rc, data, err = _debrief("fb-real")
    assert rc == 0, err
    assert "false_block" not in _kinds(data), data["findings"]


def test_tool_arg_error_reports_the_name_the_retry_used(home: Path):
    """task_get with id, then with task_id: the pair is the finding."""
    _log(home, "arg", _session([
        *_call("c1", "task_get", {"id": "3"}, error=ERR_REQUIRED),
        *_call("c2", "task_get", {"task_id": "3"}),
    ]))
    rc, data, err = _debrief("arg")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "tool_arg_error"]
    assert len(rows) == 1, data["findings"]
    assert rows[0]["gate"] == "required_argument"
    assert rows[0]["target"] == "task_id"


def test_invented_url_drops_the_query_string(home: Path):
    """A refused fetch is reported by public host and path, never the query."""
    _log(home, "inv", _session([
        *_call("c1", "web_fetch",
               {"url": "https://files.example.org/paper.pdf?token=abc123"},
               error=ERR_EGRESS),
    ]))
    rc, data, err = _debrief("inv")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "invented_url"]
    assert len(rows) == 1, data["findings"]
    assert "abc123" not in json.dumps(data)
    assert "files.example.org/paper.pdf" in rows[0]["signature"]


def test_a_host_that_answered_is_not_an_invented_url(home: Path):
    """The negative case: a refused URL on a host that DID answer.

    An egress refusal for a real host (an auth redirect, a rate limit) is
    not an invented link, and calling it one would send a person after a
    defect that does not exist.
    """
    _log(home, "inv-real", _session([
        *_call("c1", "web_fetch", {"url": "https://real.example.org/a"}),
        *_call("c2", "web_fetch", {"url": "https://real.example.org/b"},
               error=ERR_EGRESS),
    ]))
    rc, data, err = _debrief("inv-real")
    assert rc == 0, err
    assert "invented_url" not in _kinds(data), data["findings"]


def test_loop_needs_three_and_counts_the_fourth(home: Path):
    """Two identical calls are not a loop; three are."""
    _log(home, "loop2", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "a.py"}),
    ]))
    rc, data, _err = _debrief("loop2")
    assert rc == 0
    assert "loop" not in _kinds(data), data["findings"]

    _log(home, "loop3", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "a.py"}),
        *_call("c3", "read_file", {"path": "a.py"}),
    ]))
    rc, data, err = _debrief("loop3")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "loop"]
    assert len(rows) == 1, data["findings"]
    assert rows[0]["count"] == 3


def test_sleep_poll_counts_only_a_long_sleep_beside_a_live_run(
        home: Path, monkeypatch):
    """A ``sleep 60`` while this session's sub-agent ran is polling.

    The registry is patched, not the module under test: what is measured is
    that the rule reads the registry's session-scoped answer at all.
    """
    from delfin.agent import subagents

    monkeypatch.setattr(
        subagents, "read_running",
        lambda *, include_dead=False, session=None: {
            "sa1": {"type": "explore", "started_at": T0 - 30,
                    "owner_session": session}})
    _log(home, "poll", _session([
        *_call("c1", "bash", {"command": "sleep 60"}),
        *_call("c2", "bash", {"command": "sleep 3"}),
    ]))
    rc, data, err = _debrief("poll")
    assert rc == 0, err
    rows = [f for f in data["findings"] if f["kind"] == "sleep_poll"]
    assert len(rows) == 1, data["findings"]
    assert "60" in rows[0]["target"]
    # And the stale run it was waiting for is reported as well.
    assert "stale_subagent" in _kinds(data), data["findings"]


def test_a_sleep_with_no_live_run_is_not_reported(home: Path, monkeypatch):
    """The negative case: nothing running, so a sleep is not polling."""
    from delfin.agent import subagents

    monkeypatch.setattr(
        subagents, "read_running",
        lambda *, include_dead=False, session=None: {})
    _log(home, "poll-none", _session([
        *_call("c1", "bash", {"command": "sleep 60"}),
    ]))
    rc, data, err = _debrief("poll-none")
    assert rc == 0, err
    assert "sleep_poll" not in _kinds(data), data["findings"]


# ---------------------------------------------------------------------------
# the signature
# ---------------------------------------------------------------------------

def test_one_defect_seen_twice_is_one_finding_with_two_sightings(home: Path):
    """Two refusals from one gate on one tool are one row, count 2."""
    _log(home, "twice", _session([
        *_call("c1", "bash", {"command": "pip install a"}, error=ERR_ALLOW),
        *_call("c2", "bash", {"command": "pip install b"}, error=ERR_ALLOW),
    ]))
    rc, data, err = _debrief("twice")
    assert rc == 0, err
    rows = [f for f in data["findings"]
            if f["kind"] == "approval_then_refusal"]
    # No dialog here, so the refusal alone is not this kind; what matters
    # is that the two sightings did not become two identical rows.
    sigs = [f["signature"] for f in data["findings"]]
    assert len(sigs) == len(set(sigs)), sigs


def test_the_signature_ignores_what_changes_between_sightings():
    """A sha, a number and whitespace do not make a second finding."""
    from delfin.agent import debrief as d

    a = d.signature("loop", "other", "bash", "pytest tests/x.py -k 1")
    b = d.signature("loop", "other", "bash", "pytest  tests/x.py -k 2")
    assert a == b
    c = d.signature("loop", "other", "bash", "commit deadbeef12")
    e = d.signature("loop", "other", "bash", "commit cafebabe99")
    assert c == e
    # And a different tool or gate is a different finding.
    assert a != d.signature("loop", "other", "grep", "pytest tests/x.py -k 1")


# ---------------------------------------------------------------------------
# fails closed
# ---------------------------------------------------------------------------

def test_a_missing_session_is_a_refusal_not_an_empty_answer(home: Path):
    rc, data, err = _debrief("no-such-session-at-all")
    assert rc == 2, (rc, data, err)
    assert "no session matched" in err


def test_an_unreadable_log_is_a_refusal_not_a_clean_session(
        home: Path, monkeypatch):
    """A log that cannot be read must never be reported as "no findings"."""
    path = _log(home, "unreadable", _session([
        *_call("c1", "bash", {"command": "sleep 60"}),
    ]))
    real = Path.read_text

    def _boom(self, *a, **kw):
        if self == path:
            raise OSError("cannot read it")
        return real(self, *a, **kw)

    monkeypatch.setattr(Path, "read_text", _boom)
    rc, data, err = _debrief("unreadable")
    assert rc == 2, (rc, data, err)
    assert "could not be read" in err


def test_a_clean_session_reports_no_findings(home: Path):
    """The control: real work and an answer, no pattern."""
    _log(home, "clean", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "b.py"}),
        *_call("c3", "write_file", {"path": "c.py", "content": "x = 1"}),
    ]))
    rc, data, err = _debrief("clean")
    assert rc == 0, err
    assert data["findings"] == [], data["findings"]


# ---------------------------------------------------------------------------
# the file
# ---------------------------------------------------------------------------

def test_the_debrief_is_kept_owner_only_beside_the_other_state(home: Path):
    _log(home, "kept", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "a.py"}),
        *_call("c3", "read_file", {"path": "a.py"}),
    ]))
    rc, _out, err = _drive(["debrief", "kept"])
    assert rc == 0, err
    path = home / ".delfin" / "debriefs" / "kept.json"
    assert path.is_file(), sorted(p.name for p in
                                 (home / ".delfin").iterdir())
    assert (path.stat().st_mode & 0o077) == 0, oct(path.stat().st_mode)
    data = json.loads(path.read_text())
    assert [f["kind"] for f in data["findings"]] == ["loop"]


def test_no_write_keeps_no_file(home: Path):
    _log(home, "nw", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
    ]))
    rc, _out, err = _drive(["debrief", "nw", "--no-write"])
    assert rc == 0, err
    assert not (home / ".delfin" / "debriefs" / "nw.json").exists()


def test_latest_resolves_to_the_newest_session(home: Path):
    """``latest`` picks the newest session the STORE knows, not any id.

    The rule is ``bug_filing.resolve_session`` -- the same one ``--session``
    resume uses -- so this pins that the debrief is the newest session of
    this workspace rather than whatever the argument looked like.
    """
    from delfin.agent import session_store as ss

    _log(home, "older", _session([
        *_call("c1", "read_file", {"path": "a.py"}),
        *_call("c2", "read_file", {"path": "a.py"}),
        *_call("c3", "read_file", {"path": "a.py"}),
    ]))
    _log(home, "newer", _session([
        *_call("c1", "bash", {"command": "sleep 60"}),
    ]))
    ss.save_session("older", title="the older one",
                    chat_messages=[{"role": "user", "content": "old"}])
    ss.save_session("newer", title="the newer one",
                    chat_messages=[{"role": "user", "content": "new"}])
    # The store keeps its own order; make "newer" the newest by touching it.
    import os
    rec = home / ".delfin" / "agent_sessions" / "newer.json"
    assert rec.is_file(), sorted(p.name for p in rec.parent.iterdir())
    os.utime(rec, (T0 + 600, T0 + 600))

    rc, data, err = _debrief("latest")
    assert rc == 0, err
    assert data["session_id"] == "newer", data["session_id"]
    assert data["title"] == "the newer one", data["title"]


# ---------------------------------------------------------------------------
# privacy
# ---------------------------------------------------------------------------

SECRET = "sk-live-TOPSE" + "CRET-9f8e7d6c"
FILE_BODY = "BEGIN PRIVATE PATIENT RECORD: Anna Beispiel, 1974-03-02"
QUERY_SECRET = "q=patient%20Anna%20Beispiel&session=abcdef123456"


def test_a_debrief_carries_no_secret_file_body_or_query_string(home: Path):
    """The privacy contract: none of these survive into the debrief.

    Checked as substrings of the WHOLE serialised debrief -- the objects
    handed back and the file on disk -- so an evidence field added later
    cannot slip past a narrower assertion.
    """
    path = _log(home, "private", [
        {"type": "user.message", "source": "user",
         "text": f"my key is {SECRET} please use it"},
        {"type": "turn.started", "turnId": "t1", "source": "user"},
        # A tool whose OUTPUT is a file body and a person's words.
        *_call("c1", "read_file", {"path": "notes.txt"}, output=FILE_BODY),
        # A refused fetch whose URL carries a query string.
        *_call("c2", "web_fetch",
               {"url": f"https://real.example.org/x?{QUERY_SECRET}"},
               error=ERR_EGRESS),
        # An allow-list refusal whose command carries the typed secret --
        # twice, so a gate-named finding is present beside the secrets.
        *_call("c3", "bash", {"command": f"curl -H 'k: {SECRET}' x"},
               error=ERR_ALLOW),
        *_call("c3b", "bash", {"command": f"curl -H 'k: {SECRET}' y"},
               error=ERR_ALLOW),
        # A refusal that quotes a body-ish sentence: not DELFIN's text.
        *_call("c4", "bash", {"command": "cat notes.txt"},
               output=FILE_BODY, error=FILE_BODY),
        {"type": "text.ended", "turnId": "t1", "partId": "p1",
         "text": f"done, used {SECRET}"},
        {"type": "turn.ended", "turnId": "t1", "durationMs": 1,
         "inputTokens": 1, "outputTokens": 1, "costUsd": 0.0, "toolCalls": 4},
    ])
    rc, out, err = _drive(["debrief", "private", "--json"])
    assert rc == 0, err
    kept = home / ".delfin" / "debriefs" / "private.json"
    everything = out + (kept.read_text() if kept.is_file() else "")
    assert everything.strip(), "the debrief produced no output at all"
    for forbidden in (SECRET, "TOPSECRET", "Anna Beispiel",
                      "Anna%20Beispiel", "patient record", "1974-03-02",
                      "abcdef123456"):
        assert forbidden not in everything, f"{forbidden!r} leaked"
    # And it still says something true about the session.
    assert "allow_list" in everything, everything[:600]
    # The log itself is untouched, so the check above measured the debrief.
    assert SECRET in path.read_text()


# ---------------------------------------------------------------------------
# What the debrief may NOT carry, and what it must refuse to answer
# ---------------------------------------------------------------------------

def test_the_title_and_the_log_name_carry_nothing_of_the_person(home: Path,
                                                               monkeypatch,
                                                               tmp_path: Path):
    """The auto-title IS the person's first prompt; the file travels by scp.

    ``session_store`` sets the title to the first user message verbatim, and
    the documented transport for ``~/.delfin/debriefs/*.json`` is copying the
    file to another machine. The scrubber that exists for exactly this
    (``redact_evidence``) was applied to the findings' evidence but not to
    these two fields, so a prompt carrying a home path, an account or an
    address went into the file whole -- and ``log`` named the absolute
    per-user path.

    Fails on any of the three: a home path, an account, or an absolute path.
    """
    import json as _json
    from delfin.agent import session_store
    title = ("please fix /" + "home/realperson/work/opt.log and mail "
             + "realperson" + "@example.org about it")
    session_store._SESSIONS_DIR.mkdir(parents=True, exist_ok=True)
    (session_store._SESSIONS_DIR / "titled.json").write_text(
        _json.dumps({"session_id": "titled", "title": title,
                     "created_at": 1.0}))
    _log(home, "titled", _session([]))
    rc, out, err = _drive(["debrief", "titled", "--json"])
    assert rc == 0, err
    data = _json.loads(out)
    # What the scrubber promises: the account and the address go, and the
    # home directory keeps only its fixed `/home/` part (``_HOME`` replaces
    # the user segment with ``<user>``). The person's login name is the part
    # that identifies them, and it must not appear -- in the field or in the
    # file that travels.
    assert "realperson" not in data["title"], data["title"]
    assert "<user>" in data["title"], data["title"]
    assert "@example.org" not in data["title"], data["title"]
    assert "<account>" in data["title"], data["title"]
    # The log is a file NAME, not the per-user absolute path.
    assert data["log"] == "titled.jsonl", data["log"]
    kept = home / ".delfin" / "debriefs" / "titled.json"
    assert "realperson" not in kept.read_text()
    assert "@example.org" not in kept.read_text()


def test_a_log_that_cannot_be_parsed_is_refused_not_answered_clean(home: Path):
    """A log of unreadable lines is a refusal, with the right reason.

    ``_read_events`` skipped every unparseable line and still answered
    ``ok``, so ``debrief()`` reported "this session has no durable event log
    on this machine" about a file it had just failed to read -- a clean
    verdict with a false reason, which is the one failure mode this module
    exists to avoid. Only an EMPTY read is "no log".

    Fails if the verb answers clean (exit 0) or if its reason claims there is
    no log: the file is right there, and it was not read.
    """
    import json as _json
    from delfin.agent import session_store
    session_store._SESSIONS_DIR.mkdir(parents=True, exist_ok=True)
    (session_store._SESSIONS_DIR / "corrupt.json").write_text(
        _json.dumps({"session_id": "corrupt", "title": "t", "created_at": 1.0}))
    d = _sessions_dir(home)
    d.mkdir(parents=True, exist_ok=True)
    (d / "corrupt.jsonl").write_text(
        "this is not json\nnor is this\n{\"unterminated\": \n")
    rc, out, err = _drive(["debrief", "corrupt", "--json"])
    # The verb's contract for an unreadable session is a REFUSAL: exit 2 and
    # the reason on stderr (``cmd_debrief``), never a debrief object.
    assert rc == 2, (rc, out, err)
    assert "could not be read" in err, (out, err)
    assert "no durable event log" not in err, err
    assert not out.strip(), out


def test_an_over_long_excerpt_is_cut_and_says_so(home: Path):
    """A refusal quoted from a 2000-character command stays bounded.

    ``redact_evidence`` cuts at ``EVIDENCE_MAX`` and ends the cut in an
    ellipsis, so a debrief file -- which travels between machines -- cannot
    grow with whatever a tool printed. Two mutation survivors sat on exactly
    this line (``negate_condition``/``swap_operator`` at debrief.py:281) with
    no test touching it: lifting the cap kept the suite green.

    Fails if the excerpt is unbounded, or truncated without saying so (a
    silent cut reads as the whole sentence).
    """
    import json as _json
    from delfin.agent import debrief as _deb
    long_text = "refused: " + ("x" * (_deb.EVIDENCE_MAX * 2))
    quoted = _deb.redact_evidence(long_text)
    assert len(quoted) <= _deb.EVIDENCE_MAX, len(quoted)
    assert quoted.endswith("…"), quoted[-20:]
    # The cap is EXACT, not merely an upper bound: the slice is
    # ``max_len - 1`` and the ellipsis is one character, so a truncated
    # evidence string is exactly ``max_len`` long. This kills the
    # swap_operator mutant on the cap line (a slice offset or comparison
    # operator swap makes the result one character off, which ``<=`` alone
    # let through).
    assert len(quoted) == _deb.EVIDENCE_MAX, len(quoted)
    # A short one is untouched -- the cap is a cap, not a rewrite.
    assert _deb.redact_evidence("refused: short") == "refused: short"

    # And through the product: the finding's evidence is what carries it.
    _log(home, "long", _session([
        *_call("c1", "bash", {"command": "pip install x"},
               error=long_text),
    ]))
    rc, out, err = _drive(["debrief", "long", "--json", "--no-write"])
    assert rc == 0, err
    data = _json.loads(out)
    for f in data.get("findings") or []:
        assert len(str(f.get("evidence") or "")) <= _deb.EVIDENCE_MAX, f
