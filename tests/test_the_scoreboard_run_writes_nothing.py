"""`delfin-agent scoreboard` reads the stores and writes nothing.

The scoreboard's contract is that a person can run it on a machine and
it only ever *reads* the three local stores: it is a report over counts
that already exist (cli.py, `_run_scoreboard_subcommand`: "Read-only by
construction"). A report that claimed to be read-only but wrote through
the store modules it opened would silently turn a lookup into a mutation
-- on a shared cluster the very account the numbers are about.

Every test here drives the product entry point
``delfin.agent.cli.main([...])`` -- parser, routing, dispatch, exit code
-- because a test that calls ``scoreboard.collect`` directly measures
that the function exists, not that the invocation stays read-only. The
whole file runs under ``DELFIN_STATE`` in a temporary root, so the
person's own stores are neither read nor written.

Two things are asserted, in the same order a defect would arrive:

* **no store file appears.** Before the run, no store exists in the
  scratch root; after ``main([...])`` returns 0, the root is re-listed
  and any file there is named in the failure. An empty-directory
  assertion is the one that cannot be fooled by a writer that skips the
  documented paths (a cache, a lock, a `.nfs` scratch file): it lists
  what is *there*, not what the writer promised to touch.
* **the printed report is unchanged.** A writer that also reformats the
  report is a second defect; the JSON is asserted on its own shape so a
  read-only regression cannot hide inside a formatting change.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.agent import cli


@pytest.fixture(autouse=True)
def _own_state(tmp_path, monkeypatch):
    """A state root of this test's own, and never the real one.

    Same two-step as the report tests: ``DELFIN_STATE`` for the modules
    that honour it, and the two writers bound at import time redirected
    explicitly (``agent_metrics._LOG_PATH`` is bound to the home
    directory at import time, which is exactly the store the redirected
    root leaves behind -- see the "name the store" commit).
    """
    from delfin.agent import agent_metrics, outcome_tracker

    state = tmp_path / "state"
    state.mkdir()
    monkeypatch.setenv("DELFIN_STATE", str(state))
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.setattr(outcome_tracker, "_DEFAULT_PATH",
                        state / "outcome_history.jsonl")
    monkeypatch.setattr(agent_metrics, "_LOG_PATH",
                        state / "agent_metrics.jsonl")
    from delfin.agent import attribution
    attribution.reset_process()
    return state


@pytest.fixture(autouse=True)
def _never_start_a_chat(monkeypatch):
    """Any route into chat fails loudly instead of billing a turn."""
    def _refuse(args):  # pragma: no cover - only reached on the defect
        raise AssertionError(
            "'scoreboard' was routed into a chat session instead of the "
            "verb -- the invocation became a billed prompt")
    monkeypatch.setattr(cli, "cmd_chat", _refuse)


def _run(capsys, *argv):
    code = cli.main(list(argv))
    out, err = capsys.readouterr()
    return code, out, err


def test_the_run_writes_no_store_file(_own_state, capsys):
    """A scoreboard run leaves the scratch root exactly as it found it.

    The root is empty *before* the run (the report must not be the thing
    that creates its own stores), and after ``main([...])`` returns 0 the
    directory is listed again. Anything that appeared is named in the
    failure -- including files the store modules did not promise to
    write, because a cache or a lock file is still a write.
    """
    # The root starts empty: nobody has run the engine here.
    assert not list(_own_state.rglob("*")), (
        "the scratch state root already held files before the run; the "
        "test measures the scoreboard's writes only on an empty root")

    code, out, _ = _run(capsys, "scoreboard")
    assert code == 0, out

    written = sorted(str(p.relative_to(_own_state))
                     for p in _own_state.rglob("*"))
    assert not written, (
        "delfin-agent scoreboard wrote into the state root on a read-only "
        "report: " + ", ".join(written))


def test_the_run_writes_nothing_outside_the_state_root(_own_state, capsys,
                                                         tmp_path,
                                                         monkeypatch):
    """The report does not write next to the code or into the home dir.

    ``collect`` reads three stores; the defect this names is a report
    that writes its own scratch next to where it was run (a report cache,
    a plot, a temp file left behind). The working directory is watched
    as well as the state root -- and the run is made IN it: a listing of
    a directory the process never entered can only ever be empty, so the
    assertion would hold for a report that wrote into whatever directory
    it did run in.
    """
    cwd = tmp_path / "cwd"
    cwd.mkdir()
    monkeypatch.chdir(cwd)
    # The probe below proves the watch can fail before the run is judged by
    # it: a file written here is found by the same listing the assertion
    # uses. Without this, an empty result would also be what a broken
    # listing returns.
    (cwd / "canary").write_text("x", encoding="utf-8")
    assert "canary" in [p.name for p in cwd.iterdir()], (
        "the working-directory listing does not see a file that is there; "
        "the real assertion below would pass no matter what the report did")
    (cwd / "canary").unlink()

    code, _, _ = _run(capsys, "scoreboard")
    assert code == 0
    produced = sorted(p.name for p in cwd.iterdir())
    assert not produced, (
        "delfin-agent scoreboard wrote into the working directory: "
        + ", ".join(produced))
    # And the running directory really was the watched one: os.getcwd() after
    # the call is the same path, so a report that used a relative path wrote
    # here and nowhere else.
    assert Path.cwd() == cwd.resolve()


def test_the_json_report_is_read_only_and_well_formed(_own_state, capsys):
    """``--json`` prints the report and still writes nothing.

    The JSON shape is asserted so a read-only regression cannot hide
    inside a formatting change: the report's own keys are the contract,
    and a writer that changed them would be a second defect arriving
    with the first.
    """
    code, out, _ = _run(capsys, "scoreboard", "--json")
    assert code == 0, out
    data = json.loads(out)
    assert "since_s" in data, "the JSON report lost its window key"
    written = sorted(str(p.relative_to(_own_state))
                     for p in _own_state.rglob("*"))
    assert not written, (
        "delfin-agent scoreboard --json wrote into the state root: "
        + ", ".join(written))
