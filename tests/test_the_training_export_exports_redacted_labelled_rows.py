"""``delfin-agent session train``: sessions export as redacted,
measured-outcome training trajectories — and nothing less is exported.

The package's acceptance, end to end: a fixture store with a planted
credential, a home path, a colleague name and a benchmark-task session
exports with ZERO leaks; the bench row is dropped; a measured failure is
labelled failure; a source with no allow line is refused; compression
keeps every tool call. Every test drives a real entry point —
``cli.main(["session", "train", ...])`` or ``cli._save_session`` — not
the helper behind it.

Machine-independent by construction: the session store, the tool trace
and the turn metrics are the same module-level sinks the existing trace
tests redirect (``tests/test_tool_trace.py``), the credential store is
pinned to "empty and readable" except in the one test that pins what an
UNREADABLE store does, and the identity surface is the fixture's fake
one — no real account, home path or host appears anywhere here.
"""
from __future__ import annotations

import json

import pytest

ACCOUNT = "fixtureuser"           # fake by design; no real account
HOME = f"/home/{ACCOUNT}"
COLLEAGUE = "Ann Smith"           # fake colleague name
COLLEAGUE_MAIL = "ann.smith@colleague-dept.example"
FAKE_KEY = "sk-" + "a1b2c3d4e5f6" * 5 + "xy"   # shaped like a provider key

_STATE: list = []


@pytest.fixture(autouse=True)
def _capture_monkeypatch(monkeypatch):
    _STATE.clear()
    _STATE.append(monkeypatch)
    yield
    _STATE.clear()


def _fixture_store(tmp_path):
    """A session store plus the trace/metrics/identity redirects.

    Returns ``(store, paths)``. The monkeypatching mirrors
    tests/test_tool_trace.py: these sinks are module attributes and the
    product readers (``tool_trace.read``, ``turn_metrics.read``,
    ``session_store.load_session``) all resolve them at call time.
    """
    from delfin.agent import session_store as ss
    from delfin.agent import tool_trace as tt
    from delfin.agent import turn_metrics as tm
    from delfin.agent import training_export as te
    from delfin.agent import web_tools

    monkey = _STATE[0]
    monkey.delenv("DELFIN_SCRATCH_STATE", raising=False)
    store = tmp_path / "agent_sessions"
    store.mkdir()
    traces = tmp_path / "tool_traces"
    traces.mkdir()
    metrics = tmp_path / "turn_metrics"
    metrics.mkdir()

    monkey.setattr(ss, "_SESSIONS_DIR", store)
    monkey.setattr(tt, "_DIR", traces)
    monkey.setattr(tm, "_DIR", metrics)
    # The credential store is pinned readable-and-empty so the certified
    # scrubber runs its full shape pass without consulting this machine's
    # keyring; the fail-closed test overrides it with a problem marker.
    monkey.setattr(web_tools, "_known_secret_values", lambda: ())
    # The exporter's identity surface, for the fixture's identity.
    monkey.setattr(te, "identity_surface",
                   lambda: {"home": HOME, "account": ACCOUNT, "host": ""})
    return store, {"store": store, "traces": traces, "metrics": metrics}


def _write_session(store, sid, msgs=None, *, workspace="", **extra):
    rec = {"session_id": sid,
           "engine_messages": msgs if msgs is not None else _tool_msgs(),
           "model": "test-model-zeta", "workspace": workspace or str(store)}
    rec.update(extra)
    (store / f"{sid}.json").write_text(json.dumps(rec), encoding="utf-8")
    return rec


def _write_trace(paths, sid, entries):
    (paths["traces"] / f"{sid}.jsonl").write_text(
        "\n".join(json.dumps(e) for e in entries) + "\n", encoding="utf-8")


def _write_metrics(paths, sid, rows):
    (paths["metrics"] / f"{sid}.jsonl").write_text(
        "\n".join(json.dumps(r) for r in rows) + "\n", encoding="utf-8")


def _tool_msgs(user_text="fix the failing test"):
    """One engine-shaped turn that used tools: a real user message (with
    a planted home path), the synthetic machine message, the assistant's
    closing text — which CLAIMS success and must never be read as a
    label."""
    return [
        {"role": "user", "content": f"{user_text} in {HOME}/proj"},
        {"role": "user",
         "content": f"[Command results]\nexit 1 at {HOME}/proj/test_x.py"},
        {"role": "assistant", "content": "fixed, all checks pass now"},
    ]


def _tool_trace():
    """The trace entries: the call inputs carry the home path, the
    outputs carry the planted credential, colleague name and e-mail —
    the row carries the TRACE text, so that is where a leak can travel."""
    return [
        {"tool": "bash", "input": json.dumps(
            {"command": f"pytest {HOME}/proj/tests/test_x.py"}),
         "output": f"1 failed; {COLLEAGUE} <{COLLEAGUE_MAIL}> was right "
                   f"about the fixture", "ok": True, "duration_ms": 10,
         "error": "", "round": 1},
        {"tool": "edit_file", "input": json.dumps(
            {"path": f"{HOME}/proj/test_x.py"}),
         "output": f"edited; retry token {FAKE_KEY} for user {ACCOUNT}",
         "ok": True, "duration_ms": 2, "error": "", "round": 1},
    ]


def _measured_failure(paths, sid):
    """The harness's own record that this session's turn died on an
    error — a measured FAILURE the exporter may use."""
    _write_metrics(paths, sid, [{"ts": 1.0, "tool_calls": 2,
                                 "error": "RuntimeError: boom",
                                 "model": "test-model-zeta"}])


def _run_cli(tmp_path, store, paths, *, allow=None, extra=()):
    from delfin.agent import cli
    out = tmp_path / "export"
    argv = ["session", "train", "--out", str(out),
            "--sessions-root", str(store)]
    if allow is not None:
        argv += ["--allow-file", str(allow)]
    argv += list(extra)
    rc = cli.main(argv)
    card = json.loads((out / "data_card.json").read_text(encoding="utf-8"))
    rows = []
    jsl = out / "trajectories.jsonl"
    if jsl.exists():
        rows = [json.loads(x) for x in
                jsl.read_text(encoding="utf-8").splitlines() if x.strip()]
    return rc, rows, card, out


# ---------------------------------------------------------------------------
# The acceptance scenario
# ---------------------------------------------------------------------------

def test_the_acceptance_fixture_exports_with_zero_leaks(tmp_path):
    """A planted credential, home path, colleague name and e-mail leave
    the export as placeholders; the benchmark session is excluded; the
    measured failure is labelled failure."""
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-ok")
    _write_trace(paths, "s-ok", _tool_trace())
    _measured_failure(paths, "s-ok")
    from delfin.agent.benchmark import load_tasks
    bench_id = str(load_tasks()[0].id)
    _write_session(store, "s-bench", bench_task_id=bench_id)
    _write_trace(paths, "s-bench", _tool_trace())
    names = tmp_path / "names.txt"
    names.write_text(f"{COLLEAGUE}\n", encoding="utf-8")

    rc, rows, card, out = _run_cli(
        tmp_path, store, paths, extra=["--names-file", str(names)])
    assert rc == 0
    assert len(rows) == 1, card
    whole = (out / "trajectories.jsonl").read_text(encoding="utf-8")
    for leak in (FAKE_KEY, HOME, ACCOUNT, COLLEAGUE, COLLEAGUE_MAIL):
        assert leak not in whole, f"leaked: {leak}"
    assert card["counts"]["dropped_benchmark"] == 1
    row = rows[0]
    assert row["schema"] == "delfin-chat-with-tools/1"
    assert row["label"] == {"outcome": "failure",
                            "source": "turn_metrics.error"}
    assert row["meta"]["bench_task_id"] is None
    # The placeholders actually landed where the secrets were.
    assert "[PATH]" in whole and "[EMAIL]" in whole and "[NAME]" in whole


def test_a_home_path_of_another_account_is_redacted_too(tmp_path):
    """A home path inside the text that is NOT this account's own still
    leaves the export as a placeholder: the generic home-path pattern is
    what removes a colleague's directory, and the re-scan refuses the row
    if any such path survives. Without the pattern the row is withheld
    (the re-scan sees the path), which is the fail-closed answer either
    way — the test pins both halves."""
    other_home = "/home/" + "someone" + "/proj"
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-other")
    _write_trace(paths, "s-other", [
        {"tool": "bash", "input": json.dumps({"command": "ls"}),
         "output": f"see {other_home}/notes.txt", "ok": True,
         "duration_ms": 1, "error": "", "round": 1},
    ])
    _measured_failure(paths, "s-other")
    rc, rows, card, _ = _run_cli(tmp_path, store, paths)
    assert rc == 0
    assert len(rows) == 1, card
    assert other_home not in json.dumps(rows[0])
    assert "[PATH]" in json.dumps(rows[0])


def test_a_measured_failure_is_labelled_failure_not_the_models_claim(tmp_path):
    """turn_metrics says the turn died on an error: the row is labelled
    failure with that source. A session whose metrics show no error and
    whose transcript claims success is NOT exported at all."""
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-fail")
    _write_trace(paths, "s-fail", _tool_trace())
    _measured_failure(paths, "s-fail")
    _write_session(store, "s-claim")        # transcript claims success
    _write_trace(paths, "s-claim", _tool_trace())
    # s-claim has NO turn_metrics file at all: nothing measured it.
    rc, rows, card, _ = _run_cli(tmp_path, store, paths)
    assert rc == 0
    by_sess = {r["meta"]["session_id"]: r for r in rows}
    assert "s-fail" in by_sess
    assert by_sess["s-fail"]["label"] == {
        "outcome": "failure", "source": "turn_metrics.error"}
    assert "s-claim" not in by_sess, "a self-claimed success was exported"
    assert card["counts"]["refused_no_measured_outcome"] == 1


def test_a_member_session_gets_the_land_stages_measured_verdict(tmp_path):
    """The landtest record the HARNESS wrote (in the run's tree) labels
    the member's sessions; the member's own copy in its worktree is never
    consulted."""
    store, paths = _fixture_store(tmp_path)
    worktree = tmp_path / "wt-a1"
    worktree.mkdir()
    waves = tmp_path / "waves" / "run1"
    waves.mkdir(parents=True)
    (waves / "state.json").write_text(json.dumps(
        {"agents": {"a1": {"worktree": str(worktree)}}}), encoding="utf-8")
    # The harness's own record, where landcheck.record_path reads it.
    (waves / "a1.landtest_result.json").write_text(
        json.dumps({"ok": True, "head": "deadbeef"}), encoding="utf-8")
    # The member's copy in its own worktree says the opposite and must
    # never be read.
    (worktree / "scratch" / "landtest").mkdir(parents=True)
    (worktree / "scratch" / "landtest" / "result.json").write_text(
        json.dumps({"ok": False}), encoding="utf-8")

    _write_session(store, "s-member", workspace=str(worktree))
    _write_trace(paths, "s-member", _tool_trace())
    rc, rows, card, _ = _run_cli(tmp_path, store, paths,
                                 extra=["--waves-root",
                                        str(tmp_path / "waves")])
    assert rc == 0
    assert len(rows) == 1, card
    assert rows[0]["label"]["outcome"] == "success"
    assert rows[0]["label"]["source"] == "landtest:run1/a1"
    # The card's population: a member row is labelled with the run it
    # came from, not merged into the plain sessions.
    assert rows[0]["meta"]["source"] == "swarm/run1/a1"


def test_a_source_without_an_allow_line_is_refused(tmp_path):
    """Reading a store that is not the running account's own needs a
    person's allow line; without it every record is refused and counted,
    and with one line the export runs."""
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-ok")
    _write_trace(paths, "s-ok", _tool_trace())
    _measured_failure(paths, "s-ok")
    # A copy of the store standing in for an archive / colleague's tree:
    archive = tmp_path / "archive-copy"
    archive.mkdir()
    for f in store.glob("*.json"):
        (archive / f.name).write_text(f.read_text(encoding="utf-8"))

    rc, rows, card, _ = _run_cli(tmp_path, archive, paths)
    assert rc == 0
    assert rows == []
    assert card["counts"]["refused_consent"] == 1

    allow = tmp_path / "allow.txt"
    allow.write_text(f"# written by a person\n{archive}\n", encoding="utf-8")
    rc, rows, card, _ = _run_cli(tmp_path, archive, paths, allow=allow)
    assert rc == 0
    assert len(rows) == 1


def test_an_unreadable_credential_store_refuses_the_row(tmp_path):
    """FAIL CLOSED: when the held-credential store cannot be read the
    export ships NOTHING for that row and says why — an empty answer is
    not a clean answer."""
    from delfin.agent import web_tools
    store, paths = _fixture_store(tmp_path)

    class _Bad(tuple):
        problem = "keyring locked"

    # _fixture_store pinned it clean; this test marks it unreadable.
    _STATE[0].setattr(web_tools, "_known_secret_values", _Bad())
    _write_session(store, "s-ok")
    _write_trace(paths, "s-ok", _tool_trace())
    _measured_failure(paths, "s-ok")
    rc, rows, card, _ = _run_cli(tmp_path, store, paths)
    assert rc == 0
    assert rows == []
    assert card["counts"]["refused_redaction"] == 1
    assert "certified" in card["refused_redaction_examples"][0]


def test_compression_fits_the_budget_and_keeps_every_tool_call(tmp_path):
    """The compressor fits a row to the token budget; every tool call and
    its result pair survive, so the sequence stays a complete record of
    actions."""
    store, paths = _fixture_store(tmp_path)
    entries = _tool_trace() + [
        {"tool": "bash", "input": json.dumps({"command": "pytest -q"}),
         "output": "x" * 20000, "ok": True, "duration_ms": 900,
         "error": "", "round": 2}]
    _write_session(store, "s-big")
    _write_trace(paths, "s-big", entries)
    _write_metrics(paths, "s-big", [{"ts": 1.0, "tool_calls": 3,
                                     "error": "RuntimeError: boom",
                                     "model": "test-model-zeta"}])
    rc, rows, card, _ = _run_cli(tmp_path, store, paths,
                                 extra=["--max-row-tokens", "500"])
    assert rc == 0 and rows, card
    assert len(rows) == 1
    row = rows[0]
    calls = [tc for m in row["messages"] for tc in (m.get("tool_calls") or [])]
    tool_msgs = [m for m in row["messages"] if m["role"] == "tool"]
    assert len(calls) == 3 and len(tool_msgs) == 3
    assert {m["tool_call_id"] for m in tool_msgs} == {c["id"] for c in calls}
    assert any("trimmed" in m["content"] for m in tool_msgs)
    assert row["meta"].get("compressed") is True
    assert row["meta"]["tokens_estimate"] <= 500


def test_a_benchmark_tagged_run_stamps_its_record_from_the_runner_env(tmp_path,
                                                                      monkeypatch):
    """The product path that makes a benchmark session EXCLUDABLE: the
    CLI stamps the runner's own DELFIN_BENCH_TASK_ID into the saved
    session, so the exporter can see it. Driven through cli._save_session
    with a fake engine, read back with the store's own loader."""
    from pathlib import Path
    from delfin.agent import cli, session_store as ss
    store = tmp_path / "agent_sessions"
    store.mkdir()
    monkeypatch.setattr(ss, "_SESSIONS_DIR", store)
    monkeypatch.setenv("DELFIN_BENCH_TASK_ID", "eval-task-9")

    class _Engine:
        session_id = "benchrun-1"
        provider = "test"
        messages = [{"role": "user", "content": "do the task"}]

        def export_state(self):
            return {"mode": "quick", "route": [],
                    "engine_messages": list(self.messages),
                    "session_id": self.session_id}

    sid = cli._save_session(_Engine(), Path(tmp_path))
    rec = ss.load_session(sid)
    assert rec is not None
    assert rec["bench_task_id"] == "eval-task-9"


# ---------------------------------------------------------------------------
# CONTROL (passes on origin/main too): the session verbs still parse.
# ---------------------------------------------------------------------------

def test_the_session_and_messages_verbs_still_parse():
    """Every pre-existing session/message action still parses through the
    real build_parser and routes to a callable. On main the actions are
    parsed by cli.py's inline blocks; on the branch by cli_session.py --
    the behaviour, not the file, is what this pins. It passes on both."""
    from delfin.agent.cli import build_parser
    p = build_parser()
    a = p.parse_args(["session", "ls", "--limit", "3"])
    assert a.session_action == "ls" and a.limit == 3
    assert callable(a.func)
    b = p.parse_args(["session", "search", "needle"])
    assert b.session_action == "search" and b.query == "needle"
    c = p.parse_args(["session", "export", "sid-7", "--notebook", "x.ipynb"])
    assert c.session_action == "export" and c.notebook == "x.ipynb"
    d = p.parse_args(["messages", "status", "m1", "--from", "k1"])
    assert d.messages_action == "status" and d.message_id == "m1"
    assert d.from_key == "k1" and callable(d.func)


# ---------------------------------------------------------------------------
# Red on the branch's base for the reason named: the train action and the
# model-licence field do not exist there.
# ---------------------------------------------------------------------------

def test_the_train_action_reaches_the_exporter_through_the_cli(tmp_path):
    """``delfin-agent session train`` is not a help-text verb: driving
    cli.main with it writes trajectories.jsonl and data_card.json and
    the card counts the rows. Red on the base: the action does not parse
    there (SystemExit from argparse)."""
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-ok")
    _write_trace(paths, "s-ok", _tool_trace())
    _measured_failure(paths, "s-ok")
    rc, rows, card, out = _run_cli(tmp_path, store, paths)
    assert rc == 0
    assert (out / "trajectories.jsonl").is_file()
    assert card["counts"]["rows_written"] == len(rows) == 1
    assert card["row_schema"].startswith("delfin-chat-with-tools/1")


def test_an_unknown_model_row_carries_an_explicit_unknown_licence(tmp_path):
    """A row whose model has no licence entry is exported with licence
    "unknown" — the card counts it; nothing claims a licence silently.
    Red on the base: no --model-licences flag parses there."""
    store, paths = _fixture_store(tmp_path)
    _write_session(store, "s-ok")
    _write_trace(paths, "s-ok", _tool_trace())
    _measured_failure(paths, "s-ok")
    lic = tmp_path / "lic.json"
    lic.write_text(json.dumps({"other-model": "CC-BY-4.0"}),
                   encoding="utf-8")
    rc, rows, card, _ = _run_cli(tmp_path, store, paths,
                                 extra=["--model-licences", str(lic)])
    assert rc == 0 and len(rows) == 1
    assert rows[0]["meta"]["licence"] == "unknown"
    assert card["licences"] == {"unknown": 1}
