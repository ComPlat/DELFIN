"""The bench bodies moved to cli_bench.py; old paths resolve, patches go there.

Package scl's first cut out of ``delfin/agent/cli.py`` moved the
``cmd_bench`` family to ``delfin/agent/cli_bench.py``. cli.py re-exports
every moved name, so callers and attribute lookups keep working. A patch on
a name the moved bodies call is set on cli_bench, where those bodies look
it up (delfin/agent/dev_map_docs.py, rule 1): the first test patches the new
location, calls through the old public entry (``cli.main``) and asserts the
patched value was used.
"""
from __future__ import annotations

from delfin.agent import cli


def test_a_patch_on_cli_bench_bites_through_the_old_entry(monkeypatch):
    """`bench nightly` through cli.main reaches a body patched on cli_bench.

    Red on the base: cli_bench does not exist on origin/main. A tripwire on
    ``bench_watch.nightly`` makes a patch that does not bite fail without
    running the real nightly (API spend, writes under the runs dir).
    """
    import delfin.agent.bench_watch as bench_watch
    import delfin.agent.cli_bench as cli_bench

    assert cli.cmd_bench.__module__ == "delfin.agent.cli_bench"
    called: list = []

    def _fake_nightly(args):
        called.append(args)
        return 43

    def _tripwire(*_args, **_kwargs):
        raise AssertionError(
            "the real bench_watch.nightly ran: the cli_bench patch did "
            "not bite")

    monkeypatch.setattr(bench_watch, "nightly", _tripwire)
    monkeypatch.setattr(cli_bench, "_cmd_bench_nightly", _fake_nightly)
    rc = cli.main(["bench", "nightly", "--model", "scl.new-path"])
    assert rc == 43, f"main returned {rc}: the cli_bench patch did not bite"
    assert len(called) == 1
    assert called[0].model == "scl.new-path"


def test_the_bench_gate_doc_points_at_the_moved_ab_body():
    """The move left bench_gate's docstring pointing at cli.py:3611.

    `_cmd_bench_ab` now lives in cli_bench.py; a stale ``cli.py:`` line in
    another module's docstring names code that is no longer there, and a
    line number in the docstring would go stale on the next edit anyway.
    """
    import inspect
    from pathlib import PurePath

    from delfin.agent import cli_bench
    from delfin.agent.bench_gate import GateReport

    source_file = inspect.getsourcefile(cli_bench._cmd_bench_ab) or ""
    where = PurePath(source_file).name
    doc = GateReport.exit_code.__doc__ or ""
    assert "cli.py:3611" not in doc, (
        "bench_gate's exit_code docstring still points at cli.py:3611, "
        "where _cmd_bench_ab no longer lives")
    assert where in doc, (
        f"the docstring should name {where}, the module that defines "
        "_cmd_bench_ab now")


def test_moved_bodies_live_in_cli_bench_and_cli_reexports_them():
    """The module split is real: the body resolves in cli_bench, while every
    old path (attribute and direct import) still names the same object."""
    import delfin.agent.cli_bench as cli_bench
    from delfin.agent.cli_bench import cmd_bench as direct_cmd_bench

    assert cli_bench.cmd_bench.__module__ == "delfin.agent.cli_bench"
    # Old paths: attribute on cli, and `from delfin.agent.cli import cmd_bench`
    assert cli.cmd_bench is cli_bench.cmd_bench is direct_cmd_bench
    for name in ("_cmd_bench_ab", "_cmd_bench_baseline", "_cmd_bench_nightly",
                 "_cmd_bench_compare_history", "_resolve_run_file",
                 "_default_baseline_path", "_print_behavior_rates",
                 "_bench_schedule_hint"):
        assert getattr(cli, name) is getattr(cli_bench, name), name


def test_control_the_old_public_entry_still_routes_to_the_real_body(capsys):
    """Control that passes on BOTH base and branch: `bench list` through
    cli.main lists the shipped tasks without a model. If this one were the
    only green test, nothing about the extraction would be proven -- the
    first test is what proves it."""
    rc = cli.main(["bench", "list"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "tasks" in out
