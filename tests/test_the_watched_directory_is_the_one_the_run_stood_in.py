"""A watch on a directory the run never entered measures nothing.

`test_the_run_writes_nothing_outside_the_state_root` builds a `cwd`
directory, lists it before and after the report, and asserts it is empty.
It never enters it. `iterdir()` on a directory the process never made its
working directory is empty whatever the report wrote -- the assertion holds
for a report that drops a file into the directory it DID run in, which is
the defect the test names.

This file measures the watch itself, so the assertion in the test above is
worth something:

* with the process inside the watched directory, a file the report writes
  there is FOUND (a stand-in report writes one; the check must see it),
* and after the real report the same listing is empty.

The first case is the one that fails on the un-fixed test: the file is
written, and a listing of a directory the process is not in cannot see it.
"""

from __future__ import annotations

import json

import pytest

from delfin.agent import cli


@pytest.fixture
def _state(tmp_path, monkeypatch):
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
    def _refuse(args):  # pragma: no cover - only reached on the defect
        raise AssertionError("'scoreboard' was routed into a chat session")

    monkeypatch.setattr(cli, "cmd_chat", _refuse)


def test_a_file_written_where_the_run_stood_is_found(tmp_path, monkeypatch,
                                                     capsys):
    """The failing input for the watch: a report that writes into its cwd.

    The stand-in writes a relative path, exactly as a report cache or a
    plot would. The case asserts the whole property in one place, so a
    watch that went back to listing a directory the run never entered would
    fail here rather than pass silently:

    * the file IS in the directory the run stood in, and
    * a listing of a DIFFERENT directory does not see it -- which is what
      the un-fixed test's assertion amounted to.
    """
    watched = tmp_path / "cwd"
    watched.mkdir()
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(watched)

    def _writes(args):
        # A report that wrote its own scratch beside where it stood. The
        # relative path is the point: it resolves against the process cwd.
        with open("report_cache.json", "w", encoding="utf-8") as fh:
            json.dump({}, fh)
        return 0

    monkeypatch.setattr(cli, "_run_scoreboard_subcommand", _writes,
                        raising=False)
    assert cli.main(["scoreboard"]) == 0
    capsys.readouterr()

    produced = sorted(p.name for p in watched.iterdir())
    assert produced == ["report_cache.json"], (
        "the working-directory listing did not see the file the run wrote: "
        f"{produced}")
    # The shape of the defect: the same check run against a directory the
    # process is not in finds nothing, however much was written. This is
    # why the sibling file's `cwd` has to be entered.
    assert sorted(p.name for p in elsewhere.iterdir()) == []


def test_the_real_report_writes_nothing_into_the_directory_it_ran_in(
        _state, tmp_path, monkeypatch, capsys):
    """Same watch, real report: the control case.

    Passes on both sides -- which is what makes the case above a
    measurement rather than a coincidence.
    """
    watched = tmp_path / "cwd"
    watched.mkdir()
    monkeypatch.chdir(watched)

    assert cli.main(["scoreboard"]) == 0
    capsys.readouterr()

    assert sorted(p.name for p in watched.iterdir()) == []
