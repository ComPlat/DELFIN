"""Mutation kills for the handoff-replay measurement's decisive lines.

Each test names one mutated line of ``delfin/agent/longhorizon/handoff_replay.py``
and asserts the exact behaviour that line carries, so flipping it fails this
suite. The land gate runs these one mutation at a time; a survivor means a
line whose contract nothing asserts.

Lines covered (module line numbers at the time of writing):

- 112  ``_HomePatch.__exit__`` ``return False`` — a context manager that
  returns True from ``__exit__`` swallows the exception of its ``with`` body,
  so a chain error inside the redirect would be silenced instead of raised.
- 140  ``_StubClient.stream_message`` raises — the deterministic chain must
  touch no transport; a stub that answers instead would change the measured
  population's meaning.
- 184  ``_FailingClient.stream_message`` raises ``ConnectionError`` after
  counting the call — the summary path must be entered and fail, the
  documented fallback's precondition.
- 250  ``_compact`` raises ``ChainError`` when ``/compact`` was not
  dispatched — an unhandled compaction is a chain error, never a silent
  zero.
- 399  ``replay_chain`` raises ``ValueError`` when the fixture dir already
  exists — replaying into a populated directory would measure a mix of two
  runs.
- 556  ``main`` writes the ``--json`` report — the CLI's documented output
  channel; without it the measurement's numbers have no machine-readable
  record.
- 566  ``main`` reports ``chain_errors`` — a chain error must reach stderr
  and the exit code, or a broken chain reads as a clean measurement.
"""
from __future__ import annotations

import io
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


@pytest.fixture
def hr():
    """The measurement module, imported per test — never at module top.

    The land gate's mutation proof negates the module's ``__main__`` guard;
    a top-level import would then run ``main()`` at collection time with
    pytest's argv, and the SystemExit turns the whole run into
    ``INTERNALERROR`` (exit 3) — no verdict. Imported inside the test, the
    same mutant yields a normal FAILED test (exit 1): a kill, not a crash.
    """
    from delfin.agent.longhorizon import handoff_replay
    return handoff_replay


def test_home_patch_exit_returns_false_propagates_exceptions(hr):
    """Line 112 ``return False``: an exception inside the ``with`` body
    must propagate. ``_HomePatch.__exit__`` returning True would swallow it
    and a chain error would be silenced."""
    home = Path("/tmp/handoff-home-does-not-exist")
    with pytest.raises(RuntimeError):
        with hr._redirected_state(Path("/tmp/x-state"), home):
            raise RuntimeError("chain error inside the redirect")


def test_stub_client_stream_message_raises(hr):
    """Line 140: the deterministic stub raises — the chain must never
    reach the model transport. A stub that answers would change what the
    measurement measures."""
    client = hr._StubClient()
    with pytest.raises(AssertionError):
        client.stream_message(messages=[], system="", max_tokens=0)


def test_failing_client_raises_connectionerror_and_counts(hr):
    """Line 184: ``_FailingClient`` raises ``ConnectionError`` after
    counting the call — the summary path was entered and failed, which is
    the documented fallback's precondition."""
    client = hr._FailingClient()
    with pytest.raises(ConnectionError):
        client.stream_message(messages=["m"], system="", max_tokens=0)
    assert client.calls == 1  # counted BEFORE the raise


def _compact_raises_when_dispatch_is_unhandled(hr, monkeypatch):
    """Line 250: an unhandled ``/compact`` raises ``ChainError`` — a
    compaction that did not happen is a chain error, never a clean zero."""
    from delfin.agent import repl_commands as rc

    engine = SimpleNamespace(messages=[])
    workspace = Path("/tmp/handoff-compact-ws")
    ctx = rc.ReplContext(engine=engine, workspace=workspace,
                         session_id="mutant-250")
    monkeypatch.setattr(rc, "dispatch",
                        lambda cmd, c: SimpleNamespace(handled=False))
    with pytest.raises(hr.ChainError):
        hr._compact(engine, workspace, "mutant-250")


def test_compact_raises_when_dispatch_is_unhandled(hr, monkeypatch):
    _compact_raises_when_dispatch_is_unhandled(hr, monkeypatch)


def test_replay_chain_refuses_an_existing_fixture_dir(hr, tmp_path):
    """Line 399: replaying into a populated fixture dir raises ``ValueError``
    — a second run would measure a mix of two chains."""
    name = "engine_nothinglost"
    first = hr.replay_chain(name, tmp_path)
    assert first["chain_errors"] == []
    with pytest.raises(ValueError):
        hr.replay_chain(name, tmp_path)


def _fake_report(hr):
    """A minimal measurement report for driving ``main`` without a run."""
    return {"n_fixtures": 1, "population": "replaying transcripts",
            "lost_by_handoff": {h: 0 for h in hr.HANDOFFS},
            "planted_by_handoff": {h: 0 for h in hr.HANDOFFS},
            "fixtures": {}, "class_handoff": {}, "lost_items": []}


def test_main_writes_the_json_report(hr, tmp_path, monkeypatch):
    """Line 556 ``if opts.json:`` negated — the ``--json`` flag must write
    the report; without it the measurement has no machine-readable record."""
    monkeypatch.setattr(hr, "measure_population",
                        lambda *a, **k: _fake_report(hr))
    out = tmp_path / "report.json"
    rc = hr.main(["--root", str(tmp_path / "root"), "--json", str(out)])
    assert rc == 0
    report = json.loads(out.read_text("utf-8"))
    assert report["n_fixtures"] == 1
    assert report["population"] == "replaying transcripts"


def test_main_without_json_flag_writes_nothing(hr, tmp_path, monkeypatch):
    """The negative half of line 556: without ``--json`` no file appears —
    proves the flag is what gates the write, not an accident."""
    monkeypatch.setattr(hr, "measure_population",
                        lambda *a, **k: _fake_report(hr))
    out = tmp_path / "report.json"
    rc = hr.main(["--root", str(tmp_path / "root")])
    assert rc == 0
    assert not out.exists()


def test_main_reports_chain_errors(hr, tmp_path, monkeypatch, capsys):
    """Line 566 ``if summary["chain_errors"]:`` negated — a chain error must
    reach stderr and exit 2; a broken chain must never read as clean."""
    broken = _fake_report(hr)
    broken["fixtures"] = {
        "engine_x": {"chain_errors": ["compact did not dispatch"]}}
    monkeypatch.setattr(hr, "measure_population", lambda *a, **k: broken)
    rc = hr.main(["--root", str(tmp_path / "root")])
    assert rc == 2  # the mutant returns 0 here: the error is silenced
    out, err = capsys.readouterr()
    assert "CHAIN ERRORS" in out  # the header prints to stdout (line 567)
    assert "engine_x" in err  # the named errors go to stderr (line 570)
    assert "compact did not dispatch" in err


def test_main_guard_runs_the_cli_and_exits_zero(hr, tmp_path, monkeypatch,
                                                capsys):
    """Line 575 ``if __name__ == \"__main__\":`` negated (negate_condition).

    The guard is the module's CLI entry: ``run_name=\"__main__\"`` drives the
    real product path (argparse -> main), which must exit 0 on a clean
    one-fixture measurement and print the per-class table. If the guard is
    flipped, an ``import`` of the module runs ``main()`` with the import
   -time argv — under pytest that is the collector's argv, whose
    SystemExit turns the whole run into ``INTERNALERROR`` (exit 3): the
    gate records no verdict. This test pins the guard's behaviour on its
    own merit, so the mutant is a killed run (exit 1), not a crash.
    """
    import runpy
    import sys
    monkeypatch.setattr(sys, "argv",
                        ["handoff_replay", "--root", str(tmp_path / "r"),
                         "--fixtures", "engine_baseline"])
    with pytest.raises(SystemExit) as excinfo:
        runpy.run_module("delfin.agent.longhorizon.handoff_replay",
                         run_name="__main__")
    assert excinfo.value.code == 0
    out = capsys.readouterr().out
    assert "fixtures: 1" in out
    assert "population:" in out  # the population line of the report


def test_crash_run_prints_every_class_across_all_handoffs(hr, tmp_path,
                                                          monkeypatch,
                                                          capsys):
    """Line 565 ``per[h]`` -> ``per.get(h, 0)`` (dict indexer negation).

    ``--crash`` plants the ``crash_recovery`` class, which by the aggregate
    contract (``measure_population`` docstring: "a class planted nowhere at
    a handoff has no cell there") has no ``after_c1`` cell. The printer
    indexed ``per[h]`` directly, so the run died with ``KeyError:
    'after_c1'`` after printing the handoff totals — a broken chain read as
    a clean measurement. Asserted through the real CLI entry point: the
    crash run must exit 0 and print a ``class: handoff=value`` row for
    every planted class, filling absent cells with 0.

    Red on the base for its own reason: on the pre-fix tree this test
    fails with ``KeyError: 'after_c1'`` raised inside ``main`` (exit 1,
    the crash the printer carried); the control above passes on both.
    """
    import runpy
    import sys
    monkeypatch.setattr(sys, "argv",
                        ["handoff_replay", "--root", str(tmp_path / "r"),
                         "--crash"])
    with pytest.raises(SystemExit) as excinfo:
        runpy.run_module("delfin.agent.longhorizon.handoff_replay",
                         run_name="__main__")
    assert excinfo.value.code == 0
    out = capsys.readouterr().out
    # every class line carries all three handoff cells: no cell may be
    # missing, so the table is complete whatever the crash planted
    for line in out.splitlines():
        if line.startswith("  ") and ": after_c1=" in line:
            cells = line.split(": ", 1)[1]
            assert "after_c1=" in cells
            assert "after_resume=" in cells
            assert "after_c2=" in cells
            assert "KeyError" not in line
    assert "crash_recovery: after_c1=0" in out
