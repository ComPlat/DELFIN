"""A command that can spend model calls is never auto-allowed as read-only.

THE DEFECT, measured on the baseline before any change was written (scratch/PR.md
prediction 6). ``bench gate`` used to be a pure file comparison — one run file
against the committed reference, no API call — and so its entry in
``api_client._AGENT_READ_ONLY_SUBCOMMANDS`` admits a BARE POSITIONAL:

    ("bench\\s+gate", ("--json",), ("--model", "--baseline", "--runs-dir"), True)

Package b1 gives that same verb a second form, ``bench gate <branch>``, which
runs a whole suite of tasks on a model on BOTH sides. With the entry unchanged,
the exact command

    delfin-agent bench gate origin/main

still classifies as read-only — which was measured, not reasoned: pattern index
7 matched it on the untouched tree. A model that reached for it from an
unattended bash call would have spent somebody's quota without anyone being
asked. That is what the RED case below asserts.

THE FIX, and why it needs no edit to the classifier. The branch form refuses
until ``--yes`` is present (``bench_gate.cli_gate``), and ``--yes`` is
deliberately NOT in the entry's flag list. Since the classifier matches the
WHOLE command against one anchored pattern, any command carrying ``--yes``
fails it and goes to the dialog. The two halves together mean no command that
can reach the spending path is auto-allowed — a rule that holds because of what
the flag list contains, so adding a new flag to the branch form cannot silently
reopen it.

Both directions are asserted through the real permission gate (the same
``_DocToolExecutor().execute("bash", ...)`` path
tests/test_an_acting_delfin_command_is_asked.py drives), never by matching the
patterns by hand: a test that reimplemented the regex would measure its own
regex.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import delfin.agent.api_client as A

MODES = ("default", "acceptEdits")

#: The spending form. Each of these can reach ``bench_gate.cli_gate`` and run
#: the suite, so each must be put to the person.
SPENDING = [
    "delfin-agent bench gate origin/main --yes",
    "delfin-agent bench gate feat/cached-turns --yes --model kit.qwen",
    "delfin-agent bench gate --branch feat/x --yes --model kit.qwen",
    "delfin-agent bench gate feat/x --yes --repeats 5",
]

#: The older question, unchanged: a finished run against the committed
#: reference. No model call, so it stays read-only — the never-worse half.
READ_ONLY = [
    "delfin-agent bench gate runs/x.json --json",
    "delfin-agent bench gate --json",
    "delfin-agent bench gate --model kit.qwen --runs-dir runs",
]

_n = [0]


@pytest.fixture()
def ws(tmp_path, monkeypatch):
    """A DELFIN workspace: the directory shape that merges the DELFIN-only
    auto-allow entries, which is where this classification applies."""
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    d = tmp_path / "ws"
    (d / "delfin" / "agent").mkdir(parents=True)
    (d / "delfin" / "__init__.py").write_text("")
    (d / "delfin" / "agent" / "__init__.py").write_text("")
    (d / "runs").mkdir()
    return d


@pytest.fixture()
def ran(monkeypatch):
    """The shell replaced by a recorder: what is measured is the gate's
    decision, which is taken before the command would run."""
    calls: list[str] = []

    def _fake(self, arguments, perms, caged_unasked=False):
        calls.append(arguments.get("command", ""))
        return json.dumps({"stdout": "", "stderr": "", "exit_code": 0})

    monkeypatch.setattr(A._DocToolExecutor, "_execute_bash", _fake)
    return calls


def _perms(ws: Path, mode: str, asked: list | None) -> A.KitToolPermissions:
    _n[0] += 1
    p = A.KitToolPermissions(mode=mode, workspace=str(ws))
    p.task_session_id = f"delfin-cli-{_n[0]}"
    if asked is not None:
        def _cb(name, args, preview):
            asked.append((name, (args or {}).get("command", "")))
            return False
        p.confirm_callback = _cb
    return p


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", SPENDING)
def test_a_gate_that_spends_model_calls_is_asked(ws, ran, mode, cmd):
    """RED on the baseline: ``bench gate <branch>`` without --yes ran unasked
    there, and --yes did not exist. Fails if a spending form is ever classified
    read-only again — including by someone adding --yes to the read-only entry
    to silence this test, which is the wrong fix and would be caught by the
    refusal the CLI itself raises (the gate refuses without --yes, so the
    read-only entry would admit a command that cannot spend: the entry would
    then be lying about what it admits)."""
    asked: list = []
    out = A._DocToolExecutor().execute("bash", {"command": cmd},
                                       _perms(ws, mode, asked))
    assert ran == [], f"{cmd!r} reached the shell unasked in {mode}: {out}"
    assert [c for (_n_, c) in asked] == [cmd], (cmd, mode, asked, out)


@pytest.mark.parametrize("mode", MODES)
@pytest.mark.parametrize("cmd", READ_ONLY)
def test_the_run_file_form_stays_read_only(ws, ran, mode, cmd):
    """THE NEVER-WORSE HALF. The older verb made no model call and must still
    run without a question; making it ask would slow every nightly comparison
    to fix nothing. Fails if the read-only entry is narrowed too far."""
    asked: list = []
    out = A._DocToolExecutor().execute("bash", {"command": cmd},
                                       _perms(ws, mode, asked))
    assert ran == [cmd], f"{cmd!r} did not run in {mode}: {out}"
    assert asked == [], (cmd, asked)


@pytest.mark.parametrize("cmd", SPENDING)
def test_a_spending_gate_is_refused_headless_with_its_name(ws, ran, cmd):
    """No person to ask means no spend: refused, and the refusal names the
    command so the log says what was withheld."""
    out = A._DocToolExecutor().execute("bash", {"command": cmd},
                                       _perms(ws, "default", None))
    assert ran == [], f"{cmd!r} ran headless: {out}"
    assert "bench" in out


def test_the_cli_refuses_a_branch_without_the_spend_confirmation():
    """The second lock, at the entry point: even when the command was allowed
    through, the branch form refuses until the spend is confirmed.

    Driven through ``cli.main``, so this is the product's answer, not a
    helper's. Fails if the confirmation is dropped or turned into a warning.
    """
    import io
    from contextlib import redirect_stderr, redirect_stdout

    from delfin.agent import cli

    out, err = io.StringIO(), io.StringIO()
    try:
        with redirect_stdout(out), redirect_stderr(err):
            rc = cli.main(["bench", "gate", "origin/main"])
    except SystemExit as exc:
        rc = exc.code if isinstance(exc.code, int) else 2
    assert int(rc) == 2, err.getvalue()
    assert "--yes" in err.getvalue(), err.getvalue()
    # And the older question still answers the older way (exit 2 here is the
    # missing run file, which is the baseline's own behaviour, unchanged).
    err2 = io.StringIO()
    with redirect_stdout(io.StringIO()), redirect_stderr(err2):
        try:
            rc2 = cli.main(["bench", "gate", "no-such-run.jsonl"])
        except SystemExit as exc:
            rc2 = exc.code if isinstance(exc.code, int) else 2
    assert "no run file" in err2.getvalue(), err2.getvalue()
    assert int(rc2) == 2
