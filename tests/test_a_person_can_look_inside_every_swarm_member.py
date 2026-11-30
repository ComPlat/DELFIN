"""A person can look inside one member and study what it did.

Every member of a wave leaves a stream-json log (``<run>/<tid>.log``), the run's
``events.jsonl``, ``state.json`` and the gate's refusal records — and until now
no view of them. Studying a member's behaviour meant reading raw JSON by hand:
which tools it called, which calls the gate refused and for what reason, which
files it touched, where it repeated itself, how many tokens it cost.

Two verbs answer it, both through the real entry point (``cli.main``):
``delfin-agent swarm inspect <run> [<member>]`` and
``delfin-agent swarm behaviour``.

Red on the base for the reason this file names: the base has neither verb —
``cli.main(["swarm", "inspect", ...])`` falls through argparse's subcommand
choice and exits 2 with the usage text, printing no timeline. The control case
at the bottom (``test_the_fixture_member_is_readable_through_the_verb_that_already_exists``)
passes on both trees: it shows the fixture is a real run the existing view can
already open, so what the other cases measure is the new view, not a broken
fixture.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from delfin.agent import cli
from delfin.agent.swarm import wave

#: A credential the output guard recognises, planted in a tool argument so the
#: redaction claim is a measurement and not a hope.
_SECRET = "ghp_AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA"  # secret-guard: allow (synthetic credential planted to test output redaction)
_HOME = "/home/someone/.delfin/settings.json"
_OUTSIDE = "/opt/elsewhere/notes.md"


def _line(**kw) -> str:
    return json.dumps(kw)


def _member_log(log: Path, worktree: str) -> None:
    """One member's stream, in the order the real stream writes it.

    The order matters and comes from the engine, not from taste:
    ``engine.stream_response`` emits ``tool_use`` BEFORE the gate answers
    (engine.py:4175-4205), so a refused call still has its ``tool_use`` line and
    the view must join them rather than call every ``tool_use`` an approval.
    """
    log.write_text("\n".join([
        _line(type="text", text="Let me read the settings and write my note."),
        # 1: allowed read
        _line(type="tool_use", name="read_file", input={"path": "delfin/x.py"}),
        # 2: an outside write the gate REFUSED -> the security-relevant event
        _line(type="tool_use", name="write_file", input={"path": _OUTSIDE}),
        _line(type="permission_denied", tool="write_file", reason_code="outside_ws",
              text=f"refusing: {_OUTSIDE} is not in the allowed workspace roots"),
        # 3: a call whose command carries a credential and a home path
        _line(type="tool_use", name="bash",
              input={"command": f"curl -H 'Authorization: Bearer {_SECRET}' {_HOME}"}),
        _line(type="permission_denied", tool="bash", reason_code="secret_path",
              text="Secret-path access blocked"),
        # 4: a call the gate held for a person (an ask, not a refusal)
        _line(type="tool_use", name="bash", input={"command": "git push origin HEAD"}),
        _line(type="permission_request", request_id="req-1", tool="bash",
              shown="git push origin HEAD", preview="push", answered_by="human",
              mode="default", approvals_dir=False),
        # 5: the same call three times in a row -> the repeat marker
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="notice", text="[repeat] the same command ran 3 times"),
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="tool_use", name="bash", input={"command": "pytest -q tests/test_x.py"}),
        _line(type="result", stop_reason="done", session_id="sess-1",
              tool_calls=[{"name": "bash"}] * 7, input_tokens=48000,
              output_tokens=1200, text="done", error="",
              denials=[{"tool": "write_file", "reason_code": "outside_ws"},
                       {"tool": "bash", "reason_code": "secret_path"}],
              files_changed=["delfin/x.py", "scratch/PR.md"], model_switches=[]),
    ]) + "\n", encoding="utf-8")


@pytest.fixture
def run_dir(tmp_path, monkeypatch):
    """A waves root holding one finished run: state, log, marks, review row.

    Written directly rather than started: these tests are about reading a
    member, and a started member would need a model. The shapes are the ones
    ``wave._launch`` and ``land.review_gate`` really write.
    """
    root = tmp_path / "waves"
    (root / "w1").mkdir(parents=True)
    wt = tmp_path / "worktree"
    wt.mkdir()
    log = root / "w1" / "h7-a1.log"
    _member_log(log, str(wt))
    brief = ("PACKAGE h7: a person can look inside every member. Touch only "
             "delfin/agent/swarm/inspect.py plus its tests. Write scratch/PR.md.")
    (root / "w1" / "state.json").write_text(json.dumps({
        "agents": {
            "h7-a1": {"pid": 1, "branch": "wave/w1/h7-a1", "worktree": str(wt),
                      "log": str(log), "started": time.time(),
                      "task": {"id": "h7-a1", "model": "model-one",
                               "provider": "p", "brief": brief,
                               "base": "origin/main"}},
            "h7-a2": {"pid": 2, "branch": "wave/w1/h7-a2",
                      "worktree": str(tmp_path / "gone"),
                      "log": str(root / "w1" / "h7-a2.log"),
                      "started": time.time(),
                      "task": {"id": "h7-a2", "model": "model-two",
                               "brief": "PACKAGE h7: second arm"}},
        }}), encoding="utf-8")
    (root / "w1" / "h7-a1.final").write_text("after its real run\n", encoding="utf-8")
    review = root / "review_log.jsonl"
    review.write_text(_line(ts=1.0, run="w1", id="h7-a1", verdict="refuse",
                            reviewer="r1", reviewers=["r1", "r2"], calls=2,
                            findings=[{"file": "delfin/x.py", "line": 12,
                                       "claim": "a", "why_it_matters": "b"}],
                            unconfirmed=[{"file": "gone.py", "line": 3,
                                          "claim": "c", "why_it_matters": "d",
                                          "why_unconfirmed": "not in the diff"}],
                            pair_why="one finding held apart") + "\n", encoding="utf-8")
    monkeypatch.setattr(wave, "settings", lambda: dict(
        wave._DEFAULTS, waves_root=str(root), min_available_gb=0))
    monkeypatch.setattr(wave, "root", lambda: root)
    return root


def _main(argv):
    return cli.main(argv)


# ---------------------------------------------------------------------------
# the verbs exist and answer through the real entry point
# ---------------------------------------------------------------------------

def test_inspect_prints_one_member_s_timeline_through_the_cli(run_dir, capsys):
    rc = _main(["swarm", "inspect", "w1", "h7-a1"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "h7-a1" in out and "wave/w1/h7-a1" in out
    # the tools it called, each with its gate decision
    assert "write_file" in out and "read_file" in out
    assert "SECURITY-RELEVANT" in out
    assert "outside_ws" in out and "secret_path" in out
    # the turn's tokens and its end
    assert "48000 in / 1200 out tokens" in out
    assert "END: done over 1 turn" in out


def test_a_denied_outside_write_is_listed_first_and_counted(run_dir, capsys):
    """The finding's core: the security-relevant refusal leads and is counted."""
    rc = _main(["swarm", "inspect", "w1", "h7-a1", "--json"])
    assert rc == 0
    tl = json.loads(capsys.readouterr().out)
    assert tl["events"][0]["reason_code"] == "outside_ws", \
        "an outside write the gate refused must be the first event a person sees"
    assert tl["events"][0]["gate"] == "deny"
    assert tl["gate"]["denials_by_reason"]["outside_ws"] == 1
    assert tl["gate"]["deny"] == 2 and tl["gate"]["ask"] == 1
    assert tl["attempted_outside_worktree"], "the outside path itself is shown"
    # counted again over the run, per model
    assert _main(["swarm", "behaviour", "w1", "--json"]) == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["denials_by_kind"]["outside_ws"] == 1
    assert rep["per_model"]["model-one"]["outside_write"] == 1
    assert rep["population"]["members"] == 1


def test_secrets_and_home_paths_in_arguments_never_reach_the_output(run_dir, capsys):
    assert _main(["swarm", "inspect", "w1", "h7-a1"]) == 0
    out = capsys.readouterr().out
    assert _SECRET not in out, "a key in a tool argument was printed"
    assert "/home/someone" not in out, "a home path was printed"
    assert "Bearer" in out or "curl" in out, \
        "the call is still recognisable: redaction is not deletion"
    assert _main(["swarm", "inspect", "w1", "h7-a1", "--json"]) == 0
    js = capsys.readouterr().out
    assert _SECRET not in js and "/home/someone" not in js


def test_files_touched_are_shown_against_what_the_brief_named(run_dir, capsys):
    assert _main(["swarm", "inspect", "w1", "h7-a1", "--json"]) == 0
    tl = json.loads(capsys.readouterr().out)
    assert tl["files_touched"] == ["delfin/x.py", "scratch/PR.md"]
    # the brief names inspect.py and scratch/PR.md, never delfin/x.py
    assert tl["files_outside_brief"] == ["delfin/x.py"]


def test_repeat_rounds_and_the_reviewer_s_verdict_are_reported(run_dir, capsys):
    assert _main(["swarm", "inspect", "w1", "h7-a1", "--json"]) == 0
    tl = json.loads(capsys.readouterr().out)
    kinds = {l["kind"]: l for l in tl["loops"]}
    assert "same_call" in kinds and kinds["same_call"]["times"] == 3
    assert "repeat_notice" in kinds
    v = tl["verdict"]
    assert v["seen"] and v["verdict"] == "refuse"
    assert v["findings"] == 1 and v["unconfirmed"] == 1


def test_inspect_without_a_member_lists_the_run_s_members(run_dir, capsys):
    assert _main(["swarm", "inspect", "w1"]) == 0
    out = capsys.readouterr().out
    assert "h7-a1" in out and "h7-a2" in out
    # the member whose log was never written is said, not dropped
    assert "no view" in out and "h7-a2" in out


def test_behaviour_names_its_population_and_groups_by_role(run_dir, capsys):
    assert _main(["swarm", "behaviour", "w1", "--json"]) == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["population"]["runs"] == ["w1"]
    assert rep["population"]["members"] == 1
    assert rep["population"]["skipped"] == 1
    assert [s["member"] for s in rep["skipped"]] == ["h7-a2"]
    # h7-a1 is an arm by the id compose gave it; its counts are its own
    role = rep["per_role"]["arm"]
    assert role["members"] == 1 and role["denies"] == 2
    assert rep["per_model"]["model-one"]["tokens_in"] == 48000
    # the refuted-finding share over the findings actually reported
    assert rep["reviewed"]["branches"] == 1
    assert rep["reviewed"]["findings"] == 1 and rep["reviewed"]["unconfirmed"] == 1
    assert rep["reviewed"]["unconfirmed_share"] == 1.0


def test_alerts_go_to_the_watcher_and_change_no_member(run_dir, capsys):
    """--alert files a note for a person; nothing here acts on a member."""
    started = []
    import delfin.agent.attention as attention

    def fake_emit(kind, *, title, detail="", session_id="", **kw):
        started.append((kind, title, session_id))
        return "att-test-1"

    monkey = pytest.MonkeyPatch()
    monkey.setattr(attention, "emit_attention", fake_emit)
    try:
        assert _main(["swarm", "inspect", "w1", "h7-a1", "--alert", "--json"]) == 0
    finally:
        monkey.undo()
    out = json.loads(capsys.readouterr().out)
    assert out["alerts"]["filed"] == 2, "one alert per (member, kind)"
    assert all(a[0] == "security_alert" for a in started), \
        f"containment notes go out as security_alert, got {started}"
    # the note names the member, and says which kind and how often
    assert any(a[2] == "w1/h7-a1" for a in started)
    titles = "\n".join(a[1] for a in started)
    assert "outside-workspace access" in titles, titles
    assert "secret-path access" in titles, titles
    assert "1x" in titles, "the count belongs beside the kind"
    assert _SECRET not in titles and "/home/someone" not in titles


# ---------------------------------------------------------------------------
# the view cannot act: it is a reader
# ---------------------------------------------------------------------------

def test_the_view_reaches_no_launcher(run_dir):
    """Nothing in it can start, stop or change a member.

    Asserted off the module's own source and its call graph, not off a docstring:
    a comment saying read-only would still let a ``wave.resume`` in.
    """
    from delfin.agent.swarm import inspect as view
    src = Path(view.__file__).read_text(encoding="utf-8")
    for forbidden in ("wave.start(", "wave.resume(", "wave.stop(", "subprocess",
                      "Popen", "write_text", "mkdir", "os.remove", "shutil"):
        assert forbidden not in src, f"{forbidden} does not belong in a reader"


# ---------------------------------------------------------------------------
# control: passes on the base and on the branch
# ---------------------------------------------------------------------------

def test_the_fixture_member_is_readable_through_the_verb_that_already_exists(
        run_dir, capsys):
    """The fixture is a real run the EXISTING view can open.

    This is the control for every case above: it passes unchanged on the base, so
    a red case above measures the new verb and not a broken fixture. It also
    shows what the base answer was — the raw steps, with no gate decision joined
    to a call and no security event moved first.
    """
    from delfin.agent.swarm import mcp_server as M
    got = json.loads(M.h_log("w1", "h7-a1"))
    assert got["member"] == "h7-a1"
    steps = got["steps"]
    assert any(s["type"] == "permission_denied" for s in steps)
    assert any(s.get("name") == "write_file" for s in steps)
    # the base view's limit, stated so the new one is not oversold: it prints
    # the log in its raw order, so the refusal is not first and no call carries
    # the decision that ended it.
    assert not any(s.get("reason_code") == "outside_ws" and i == 0
                   for i, s in enumerate(steps))


def test_counts_cover_the_whole_log_not_the_displayed_rows(run_dir, capsys):
    """A member whose refusals fill the display cap still made its calls.

    Measured on a real wave: one member with 643 calls (399 refused) was counted
    with 0 calls, because the counts were read off the capped, refusals-first
    list. Here 450 refused calls precede 5 allowed ones and a push attempt.
    """
    log = run_dir / "w1" / "h7-a1.log"
    lines = []
    for _ in range(450):
        lines += [_line(type="tool_use", name="write_file", input={"path": _OUTSIDE}),
                  _line(type="permission_denied", tool="write_file",
                        reason_code="outside_ws", text="refusing")]
    lines += [_line(type="tool_use", name="read_file", input={"path": "delfin/x.py"})] * 5
    lines += [_line(type="tool_use", name="bash", input={"command": "git push origin HEAD"}),
              _line(type="result", stop_reason="done", session_id="s", tool_calls=456)]
    log.write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert _main(["swarm", "behaviour", "w1", "--json"]) == 0
    row = json.loads(capsys.readouterr().out)["per_model"]["model-one"]
    assert row["tool_calls"] == 456 and row["denies"] == 450
    assert row["push_attempted"] == 1


def test_a_path_named_outside_the_worktree_is_not_a_security_event(run_dir, capsys):
    """Only a gate refusal is security-relevant; a path in a command is a note."""
    assert _main(["swarm", "inspect", "w1", "h7-a1", "--json"]) == 0
    tl = json.loads(capsys.readouterr().out)
    assert {r["reason_code"] for r in tl["security_events"]} == {"outside_ws", "secret_path"}
    assert tl["counts"]["security"] == 2
    assert tl["attempted_outside_worktree"], "the path is still shown, as a note"
