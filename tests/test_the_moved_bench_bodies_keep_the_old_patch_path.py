"""The bench bodies moved to cli_bench.py, and a patch on the OLD path bites.

Package scl's first cut out of ``delfin/agent/cli.py`` moved the
``cmd_bench`` family to ``delfin/agent/cli_bench.py``. The risk every
extraction of this repo carries (docs, delfin/agent/dev_map_docs.py rule 1)
is the silent unbinding: a plain ``from .cli_bench import cmd_bench`` keeps
callers working, but a test that patches
``monkeypatch.setattr(agent_cli, "_cmd_bench_nightly", ...)`` stops taking
effect, because the moved code resolves its globals in cli_bench's module
dict and the patched value sitting on cli.py is never read.

This test drives the product entry point (``cli.main``) with the ``bench
nightly`` verb and a patched body on the OLD module path, and asserts the
patched body ran -- which is exactly what fails on a plain re-export, and
what cannot even be imported on the base (no cli_bench module there yet).
The control test at the bottom passes before and after the move: it pins
the behaviour a plain re-export would also keep (old import paths resolve),
so a green run of the first test is not credited to a weaker claim.
"""
from __future__ import annotations

from delfin.agent import cli


def test_a_patch_on_the_old_cli_path_bites_inside_the_moved_bodies(monkeypatch):
    """`bench nightly` through cli.main must reach cli.py's patched body.

    cmd_bench lives in cli_bench.py now; its call to _cmd_bench_nightly is
    an intra-family call that a plain re-export would resolve against
    cli_bench's own globals -- the patch would be silently ignored and the
    real nightly would try to run. The seam (_bench_symbol in cli_bench.py)
    must prefer the attribute set on delfin.agent.cli instead.
    """
    called: list = []

    def _fake_nightly(args):
        called.append(args)
        return 42

    # Red on the base for its own reason: on origin/main the body had not
    # moved, so cmd_bench resolved in cli.py and this assertion fails.
    assert cli.cmd_bench.__module__ == "delfin.agent.cli_bench"
    import delfin.agent.cli_bench as cli_bench

    # Tripwire: if a future tree breaks the seam (plain re-export), the moved
    # body resolves against cli_bench's own globals. Without this, that
    # mutant would call the REAL bench_watch.nightly, which spends API money
    # and writes under the runs dir before the assertion fails. With it, the
    # broken-seam tree returns 7 and the assertion fails harmlessly.
    monkeypatch.setattr(cli_bench, "_cmd_bench_nightly",
                        lambda args: 7)
    monkeypatch.setattr(cli, "_cmd_bench_nightly", _fake_nightly)
    rc = cli.main(["bench", "nightly", "--model", "scl.probe"])
    assert rc == 42, f"main returned {rc}: the patched body did not run"
    assert len(called) == 1
    assert called[0].model == "scl.probe"


def test_a_patch_on_the_new_cli_bench_path_is_honoured(monkeypatch):
    """A test that patches the module that now holds the code must bite.

    The repository's own extraction rule (dev_map_docs.py) tells a test
    author to move the patch to the new module path. The seam must therefore
    honour a patch set on cli_bench itself when the old path is unpatched,
    instead of silently resolving the re-exported original from cli.py.
    """
    import delfin.agent.bench_watch as bench_watch
    import delfin.agent.cli_bench as cli_bench

    called: list = []

    def _fake_nightly(args):
        called.append(args)
        return 43

    def _tripwire(*_args, **_kwargs):
        raise AssertionError(
            "the real bench_watch.nightly ran: the new-path patch was "
            "silently ignored by the seam")

    monkeypatch.setattr(bench_watch, "nightly", _tripwire)
    monkeypatch.setattr(cli_bench, "_cmd_bench_nightly", _fake_nightly)
    rc = cli.main(["bench", "nightly", "--model", "scl.new-path"])
    assert rc == 43, f"main returned {rc}: the new-path patch did not bite"
    assert len(called) == 1
    assert called[0].model == "scl.new-path"


def test_the_old_path_wins_when_both_paths_are_patched(monkeypatch):
    """The documented precedence keep: old path over new path."""
    import delfin.agent.cli_bench as cli_bench

    old = lambda args: 42  # noqa: E731
    new = lambda args: 43  # noqa: E731
    monkeypatch.setattr(cli, "_cmd_bench_nightly", old)
    monkeypatch.setattr(cli_bench, "_cmd_bench_nightly", new)
    assert cli_bench._bench_symbol("_cmd_bench_nightly") is old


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


def test_unpatched_the_seam_resolves_to_the_moved_own_object():
    """Control for the seam itself: with nothing patched on cli.py, the
    lookup answers with cli_bench's own object (identity, not a copy), so
    the seam adds no indirection cost to the normal call."""
    import delfin.agent.cli_bench as cli_bench

    assert cli_bench._bench_symbol("_cmd_bench_ab") is cli_bench._cmd_bench_ab
    assert cli_bench._bench_symbol("_BENCH_SCHEDULE_HINT") is \
        cli_bench._BENCH_SCHEDULE_HINT


def test_control_the_old_public_entry_still_routes_to_the_real_body(capsys):
    """Control that passes on BOTH base and branch: `bench list` through
    cli.main lists the shipped tasks without a model. If this one were the
    only green test, nothing about the extraction would be proven -- the
    first test is what proves it."""
    rc = cli.main(["bench", "list"])
    out = capsys.readouterr().out
    assert rc == 0
    assert "tasks" in out
