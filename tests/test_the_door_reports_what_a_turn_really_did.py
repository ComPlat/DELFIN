"""A program reading a turn learns what the turn really did.

Measured on the Pi on 2026-12-01 through the Claude Code door (Jan, six
findings):

- a turn that gave no answer text, or that the backend cut at its token
  limit, read stop "done" with the harness's own "[empty turn]" sentence in
  the answer field;
- a full answer with DELFIN's plan-mode sentence appended read as if the
  model had written it, and the refused calls were not in the result;
- a task running for minutes showed nothing but "running";
- the count check read "höchstens 20 Zeilen" (a bound from the task) and
  "(11 Stellen)" (digits) as counts and flagged a correct answer.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent import remote_gate as gate
from delfin.agent import turn_outcome
from delfin.agent import verify_guard
from test_the_flags_a_run_can_be_bounded_by import _StubEngine, _no_tty


# -- the stop reasons ---------------------------------------------------------

@pytest.mark.parametrize("engine_stop, expected, code", [
    ("length", "max_tokens", 12),
    ("max_tokens", "max_tokens", 12),
    ("empty_turn", "empty", 13),
])
def test_a_cut_or_empty_turn_has_its_own_stop_reason(engine_stop, expected, code):
    stop = turn_outcome.classify(error="", engine_stop_reason=engine_stop,
                                 denials=[], ended_on_denial=False)
    assert stop == expected
    assert turn_outcome.EXIT_CODES[stop] == code
    assert len(set(turn_outcome.EXIT_CODES.values())) == len(turn_outcome.EXIT_CODES)


def _stream(monkeypatch, tmp_path, capsys, engine, run_once=None):
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: engine)
    monkeypatch.setattr(agent_cli, "_save_session",
                        lambda e, root, **kw: e.session_id)
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda e, args: "")
    if run_once is not None:
        monkeypatch.setattr(agent_cli, "_run_once", run_once)
    _no_tty(monkeypatch)
    rc = agent_cli.main(["-p", "do it", "--output-format", "stream-json"])
    return rc, [json.loads(ln) for ln in capsys.readouterr().out.splitlines() if ln.strip()]


def test_a_turn_without_answer_text_ends_empty_and_says_what_was_seen(
        monkeypatch, tmp_path, capsys):
    engine = _StubEngine([])
    engine.last_empty_turn = {"thinking_chars": 5120, "tool_calls": 0, "seconds": 61.0}
    rc, events = _stream(monkeypatch, tmp_path, capsys, engine)
    assert events[-1]["stop_reason"] == "empty"
    assert rc == turn_outcome.EXIT_CODES["empty"]
    info = [e for e in events if e["type"] == "run_info"][0]
    assert info["empty_turn"] == {"thinking_chars": 5120, "tool_calls": 0, "seconds": 61.0}


def test_the_stream_starts_with_the_session_the_result_ends_with(
        monkeypatch, tmp_path, capsys):
    _, events = _stream(monkeypatch, tmp_path, capsys, _StubEngine([("text", "hi", "")]))
    assert events[0] == {"type": "session", "session_id": "sid-1"}
    assert events[-1]["session_id"] == "sid-1"


def test_run_info_keeps_the_models_answer_apart_from_delfins_notes(
        monkeypatch, tmp_path, capsys):
    engine = _StubEngine([])
    engine.last_model_answer = "Die Tabelle hat 10 Zeilen."
    full = "Die Tabelle hat 10 Zeilen.\n\n_Plan mode: 1 action in this turn was refused._"
    _, events = _stream(monkeypatch, tmp_path, capsys, engine,
                        run_once=lambda e, p, **kw: {"text": full, "tool_calls": [],
                                                     "input_tokens": 1, "output_tokens": 1,
                                                     "error": ""})
    info = [e for e in events if e["type"] == "run_info"][0]
    assert info["answer"] == "Die Tabelle hat 10 Zeilen."
    assert info["notes"] == "_Plan mode: 1 action in this turn was refused._"
    assert events[-1]["text"] == full, "the result keeps what the terminal shows"


def test_the_plan_mode_sentence_counts_one_action_in_the_singular():
    src = (Path(agent_cli.__file__).parent / "api_client.py").read_text(encoding="utf-8")
    assert "this turn {'was' if _refused == 1 else 'were'} refused." in src


# -- the door ------------------------------------------------------------------

def _job(tmp_path, monkeypatch, events, request=None):
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    job = "b" * 32
    jdir = gate.jobs_dir() / job
    jdir.mkdir(parents=True)
    (jdir / "out.jsonl").write_text("".join(json.dumps(e) + "\n" for e in events),
                                    encoding="utf-8")
    if request is not None:
        (jdir / "request.json").write_text(json.dumps(request), encoding="utf-8")
    return job, jdir


def test_a_running_task_shows_its_session_its_tool_calls_and_its_time(tmp_path, monkeypatch):
    import time
    job, jdir = _job(tmp_path, monkeypatch, [
        {"type": "session", "session_id": "s-42"},
        {"type": "tool_use", "name": "bash", "input": {}},
        {"type": "tool_use", "name": "read_file", "input": {}},
    ], request={"started_at": time.time() - 90})
    (jdir / "pid").write_text("1")
    monkeypatch.setattr(gate, "_alive", lambda pid: True)
    out = gate.job_status(job)
    assert out["running"] is True
    assert out["session_id"] == "s-42"
    assert out["tool_calls"] == 2
    assert 85 <= out["elapsed_s"] <= 200


def test_the_result_gives_the_answer_the_notes_and_the_refusals_apart(tmp_path, monkeypatch):
    job, _ = _job(tmp_path, monkeypatch, [
        {"type": "session", "session_id": "s-7"},
        {"type": "run_info", "provider": "kit", "model": "m", "effort": "", "duration_s": 3.0,
         "answer": "42", "notes": "_Plan mode: 1 action in this turn was refused._"},
        {"type": "result", "text": "42\n\n_Plan mode: 1 action in this turn was refused._",
         "error": "", "stop_reason": "refused", "session_id": "s-7",
         "denials": [{"tool": "write_file", "reason_code": "plan_mode"}]},
    ])
    out = gate.job_status(job)
    assert out["done"] is True
    assert out["answer"] == "42"
    assert out["notes"].startswith("_Plan mode")
    assert out["denials"] == [{"tool": "write_file", "reason_code": "plan_mode"}]
    assert "why_no_answer" not in out


def test_an_empty_turn_says_why_there_is_no_answer(tmp_path, monkeypatch):
    job, _ = _job(tmp_path, monkeypatch, [
        {"type": "run_info", "provider": "blablador", "model": "h", "effort": "high",
         "duration_s": 300.0, "answer": "", "notes": "[empty turn] ...",
         "empty_turn": {"thinking_chars": 90000, "tool_calls": 0}},
        {"type": "result", "text": "[empty turn] ...", "error": "", "stop_reason": "max_tokens",
         "session_id": "s-1"},
    ])
    out = gate.job_status(job)
    assert out["answer"] == ""
    assert out["why_no_answer"] == "max_tokens"
    assert out["empty_turn"]["thinking_chars"] == 90000


# -- the count check -------------------------------------------------------------

@pytest.mark.parametrize("text", [
    "Die Tabelle soll höchstens 20 Zeilen haben.",
    "Bitte maximal 5 Dateien anlegen.",
    "Keep it to at most 3 files.",
    "Gesamtenergie: -5.070322476 Eh (11 Stellen)",
])
def test_a_bound_or_a_digit_count_is_no_count_claim(text):
    assert verify_guard._count_claims(text) == []


def test_a_plain_count_is_still_a_count():
    assert [n for n, _ in verify_guard._count_claims("Ich habe 20 Zeilen geschrieben.")] == [20]


@pytest.mark.parametrize("text, count", [
    # The bound must stand right before the number: a bound elsewhere in the
    # sentence leaves the count a count.
    ("Höchstens eine Minute später hatte ich 20 Zeilen geschrieben.", 20),
    ("Die Datei hat 12 Zeilen, höchstens zwei davon sind leer.", 12),
    ("The table has 12 rows, at most two of them are empty.", 12),
    ("Die Datei hat 17 Zeilen; bis zu diesem Punkt fehlt nichts.", 17),
    ("Es sind 11 Dateien.", 11),
])
def test_a_count_next_to_a_bound_word_is_still_a_count(text, count):
    assert [n for n, _ in verify_guard._count_claims(text)] == [count]


# -- every swarm reader takes a real stream, first line to last -----------------

def test_the_swarm_reads_a_real_stream_from_its_first_line_to_its_last(
        monkeypatch, tmp_path, capsys):
    """A real `chat -p --output-format stream-json` run, written to a member's
    log, through every swarm reader: the last result, the real-run summary,
    the friction records and a member's timeline. The new first line
    (`session`) and `run_info` are read, not mistaken for work."""
    from delfin.agent.swarm import friction, inspect as swarm_inspect, realrun, wave

    engine = _StubEngine([("text", "Ich lese die Datei. ", ""),
                          ("tool", "read_file", '{"path": "a.txt"}'),
                          ("text", "Sie hat 3 Zeilen.", "")])
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: engine)
    monkeypatch.setattr(agent_cli, "_save_session", lambda e, root, **kw: e.session_id)
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda e, args: "")
    _no_tty(monkeypatch)
    agent_cli.main(["-p", "do it", "--output-format", "stream-json"])
    text = capsys.readouterr().out
    lines = [ln for ln in text.splitlines() if ln.strip()]
    assert json.loads(lines[0])["type"] == "session"
    assert json.loads(lines[-1])["type"] == "result"

    root = tmp_path / "waves"
    (root / "w1").mkdir(parents=True)
    log = root / "w1" / "m1.log"
    log.write_text(text, encoding="utf-8")
    wt = tmp_path / "wt"
    wt.mkdir()
    (root / "w1" / "state.json").write_text(json.dumps({"agents": {"m1": {
        "pid": 1, "branch": "wave/w1/m1", "worktree": str(wt), "log": str(log),
        "task": {"id": "m1", "model": "m", "brief": "PACKAGE m1"}}}}), encoding="utf-8")
    monkeypatch.setattr(wave, "settings", lambda: dict(
        wave._DEFAULTS, waves_root=str(root), min_available_gb=0))
    monkeypatch.setattr(wave, "root", lambda: root)

    last = wave._last_result(log)
    assert last["stop_reason"] == "done" and last["session_id"] == "sid-1"

    summary = realrun._summary(text)
    assert summary["stop"] == "done" and summary["tools"] == 1
    assert summary["answer"].endswith("Sie hat 3 Zeilen.")

    recs = list(friction.records(lines))
    assert ("end", "done", "tool_calls=1") in [r[:3] for r in recs]
    assert not [r for r in recs if r[0] == "stop"]

    view = swarm_inspect.timeline("w1", "m1")
    assert len(view["turns"]) == 1 and view["turns"][0]["stop_reason"] == "done"
    kinds = [row["kind"] for row in view["events"]]
    assert "tool" in kinds
    assert not [k for k in kinds if k.startswith("other:")], kinds


def test_the_swarm_sees_an_empty_turn_as_a_stop_and_not_as_done(
        monkeypatch, tmp_path, capsys):
    from delfin.agent.swarm import friction, realrun

    engine = _StubEngine([])
    engine.last_empty_turn = {"thinking_chars": 4000, "tool_calls": 0}
    _no_tty(monkeypatch)
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: tmp_path))
    monkeypatch.setattr(agent_cli, "_build_engine", lambda args: engine)
    monkeypatch.setattr(agent_cli, "_save_session", lambda e, root, **kw: e.session_id)
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda e, args: "")
    agent_cli.main(["-p", "do it", "--output-format", "stream-json"])
    text = capsys.readouterr().out
    assert realrun._summary(text)["stop"] == "empty"
    recs = list(friction.records(text.splitlines()))
    assert ("stop", "empty") in [r[:2] for r in recs]


@pytest.mark.parametrize("text, count", [
    ("Es sind mindestens 31 Dateien im Ordner.", 31),
    ("I found about 30 files there.", 30),
    ("Die Tabelle hat über 12 Zeilen.", 12),
])
def test_a_lower_bound_or_an_estimate_is_still_a_count(text, count):
    """Only an UPPER bound is a limit. "mindestens 31 Dateien" claims how
    many there are, and a truncated listing cannot back it."""
    assert [n for n, _ in verify_guard._count_claims(text)] == [count]
